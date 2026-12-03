# What the three ports share: errors, reading columns from a table, Stata's percentiles and
# variance, kernel weights, and the inverses Mata's code calls.

"""
    DiscontinuityError(msg)

The error every function of the package throws when its input cannot be used.
"""
struct DiscontinuityError <: Exception
    msg::String
end
Base.showerror(io::IO, e::DiscontinuityError) = print(io, "DiscontinuityError: ", e.msg)

fail(msg::AbstractString) = throw(DiscontinuityError(String(msg)))

# ----------------------------------------------------------------------------------------
# Columns

# A column of any Tables.jl table, by name.
function column(table, name::Union{Symbol,AbstractString})
    cols = Tables.columns(table)
    s = Symbol(name)
    names = Tables.columnnames(cols)
    if !(s in names)
        near = [String(n) for n in names if lowercase(String(n)) == lowercase(String(s))]
        fail("the table has no column :$s" * (isempty(near) ? "" : "; did you mean :$(near[1])?"))
    end
    return Tables.getcolumn(cols, s)
end

# Whether a value counts as present. Stata has one missing value; here `missing`, `nothing`,
# NaN and the infinities all count as missing. Stata cannot hold an infinity (`log(0)` is its
# missing value), so a row with one is a row Stata would drop.
present(v) = !(v === missing || v === nothing || (v isa AbstractFloat && !isfinite(v)))

# Marks with `false` each row whose value in `v` is missing.
function present!(keep::Vector{Bool}, v::AbstractVector)
    length(v) == length(keep) || fail("columns differ in length ($(length(v)) and $(length(keep)))")
    @inbounds for i in eachindex(keep, v)
        keep[i] && !present(v[i]) && (keep[i] = false)
    end
    return keep
end

# The rows of `v` that `keep` marks, as Float64.
function floats(v::AbstractVector, keep::AbstractVector{Bool})::Vector{Float64}
    out = Vector{Float64}(undef, count(keep))
    j = 0
    @inbounds for i in eachindex(v, keep)
        keep[i] || continue
        x = v[i]
        x isa Real || fail("a column used as a number holds a value of type $(typeof(x))")
        out[j += 1] = Float64(x) + 0.0          # Stata has no -0.0, and unique() would count it apart from 0.0
    end
    return out
end

# A cluster column as integer codes 1, 2, ... in ascending order of the values, which is the
# order Stata's `egen group()` gives a string column and Mata's `order()` gives a numeric one.
function codes(v::AbstractVector, keep::AbstractVector{Bool})::Vector{Int}
    vals = [v[i] for i in eachindex(v, keep) if keep[i]]
    levels = sort!(unique(vals))
    lookup = Dict(l => k for (k, l) in enumerate(levels))
    return [lookup[x] for x in vals]
end

# ----------------------------------------------------------------------------------------
# Stata's summary statistics

# `_pctile x, p(p)` without weights: with P = n p / 100, the mean of the P-th and next order
# statistics when P is a whole number, and the ceil(P)-th otherwise.
function stata_pctile(sorted::AbstractVector{Float64}, p::Real)
    n = length(sorted)
    n == 0 && return NaN
    P = n * p / 100
    i = floor(Int, P)
    if P == i
        i <= 0 && return sorted[1]
        i >= n && return sorted[n]
        return (sorted[i] + sorted[i+1]) / 2
    end
    return sorted[min(i + 1, n)]
end

# The variance with n - 1 in the denominator, as Stata's `summarize` and Mata's `variance()`.
function stata_var(x::AbstractVector{Float64})
    n = length(x)
    n < 2 && return NaN
    m = sum(x) / n
    s = 0.0
    @inbounds for v in x
        s += (v - m)^2
    end
    return s / (n - 1)
end

# ----------------------------------------------------------------------------------------
# Kernels

# The kernel's name as the ports use it; Stata accepts the first three letters too.
function kernelname(k::Union{Symbol,AbstractString})
    s = lowercase(String(k))
    s in ("tri", "triangular") && return :triangular
    s in ("epa", "epanechnikov") && return :epanechnikov
    s in ("uni", "uniform") && return :uniform
    fail("kernel = :$k is not one of :triangular, :epanechnikov and :uniform")
end

# rdrobust_kweight: K((x - c) / h) / h.
function kweight(x::AbstractVector{Float64}, c::Float64, h::Float64, kernel::Symbol)
    w = similar(x)
    @inbounds for i in eachindex(x)
        u = (x[i] - c) / h
        a = abs(u)
        w[i] = if kernel === :epanechnikov
            a <= 1 ? 0.75 * (1 - u^2) / h : 0.0
        elseif kernel === :uniform
            a <= 1 ? 0.5 / h : 0.0
        else
            a <= 1 ? (1 - a) / h : 0.0
        end
    end
    return w
end

# ----------------------------------------------------------------------------------------
# Inverses as Mata computes them

# Mata's `cholinv()`: the inverse of a symmetric positive definite matrix, read from its lower
# triangle, or `nothing` where Mata returns missing values: when the Cholesky factorisation
# fails, or a diagonal element of the factor G is at most 1e-13 trace(|G|) / n.
function cholinv(A::AbstractMatrix{Float64})
    F = cholesky(Symmetric(Matrix(A), :L); check = false)
    issuccess(F) || return nothing
    G = F.L
    n = size(G, 1)
    eta = 1e-13 * sum(abs(G[i, i]) for i in 1:n) / n
    any(G[i, i] <= eta for i in 1:n) && return nothing
    return inv(F)
end

# Mata's `pinv()`: the Moore-Penrose inverse by singular value decomposition, treating as zero
# the singular values below tol = rows(A) * max(singular values) * epsilon(1).
function mata_pinv(A::AbstractMatrix{Float64})
    F = svd(Matrix(A))
    isempty(F.S) && return zeros(size(A, 2), size(A, 1))
    tol = size(A, 1) * maximum(F.S) * eps(1.0)
    Sinv = [s > tol ? 1 / s : 0.0 for s in F.S]
    return F.V * Diagonal(Sinv) * F.U'
end

# Mata's quadcross(A, B) and quadcross(A, w, B): A'B and A' diag(w) B with each sum accumulated
# in double-double precision (Mata accumulates in quad precision) and rounded once at the end.
# Products are split exactly with fma, the running sum with TwoSum. The pilot fits of bandwidth
# selection invert ill-conditioned matrices of powers up to the fifth, where plain sums leave
# the bandwidths 1e-10 from Stata's.
function quadcross(A::AbstractVecOrMat{Float64}, w::Union{Nothing,AbstractVector{Float64}},
                   B::AbstractVecOrMat{Float64})
    n = size(A, 1)
    size(B, 1) == n || throw(DimensionMismatch("quadcross: $(size(A, 1)) and $(size(B, 1)) rows"))
    w === nothing || length(w) == n || throw(DimensionMismatch("quadcross: weights"))
    ka = size(A, 2); kb = size(B, 2)
    out = Matrix{Float64}(undef, ka, kb)
    same = A === B
    @inbounds for j in 1:kb, i in 1:ka
        same && i > j && continue                # the lower triangle is copied below
        hi = 0.0; lo = 0.0
        for r in 1:n
            a = w === nothing ? A[r, i] : A[r, i] * w[r]
            b = B[r, j]
            x = a * b
            e = fma(a, b, -x)
            s = hi + x
            t = s - hi
            lo += ((hi - (s - t)) + (x - t)) + e
            hi = s
        end
        out[i, j] = hi + lo
    end
    if same
        @inbounds for j in 1:kb, i in j+1:ka
            out[i, j] = out[j, i]
        end
    end
    return out
end
quadcross(A::AbstractVecOrMat{Float64}, B::AbstractVecOrMat{Float64}) = quadcross(A, nothing, B)
