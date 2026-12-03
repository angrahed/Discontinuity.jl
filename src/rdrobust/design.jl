# The data of an RD design, laid out for local-polynomial fits: each side of the cutoff with its
# rows ordered by distance from the cutoff, nearest first, so that the rows a bandwidth h gives
# positive weight are the first n(h). Kernels and variance estimators are types.

# ----------------------------------------------------------------------------------------
# Kernels

"""
    RDKernel

A kernel of [`rdrobust`](@ref): `Triangular()`, `Epanechnikov()` or `Uniform()`, or a type of
your own that defines `kernelweight(k, a)` (the weight at a distance of `a` bandwidths from
the cutoff, `0 <= a <= 1`), `inside(k, a)` (whether a row at `a` gets positive weight) and
`bwconstant(k)` (the constant of the first pilot bandwidth).
"""
abstract type RDKernel end
struct Triangular <: RDKernel end
struct Epanechnikov <: RDKernel end
struct Uniform <: RDKernel end

@inline kernelweight(::Triangular, a::Float64) = 1 - a
@inline kernelweight(::Epanechnikov, a::Float64) = 0.75 * (1 - a^2)
@inline kernelweight(::Uniform, a::Float64) = 0.5
@inline inside(::RDKernel, a::Float64) = a < 1          # the weight is zero at a = 1
@inline inside(::Uniform, a::Float64) = a <= 1
bwconstant(::Triangular) = 2.576
bwconstant(::Epanechnikov) = 2.34
bwconstant(::Uniform) = 1.843
kernellabel(::Triangular) = "Triangular"
kernellabel(::Epanechnikov) = "Epanechnikov"
kernellabel(::Uniform) = "Uniform"
kernellabel(k::RDKernel) = string(nameof(typeof(k)))

rdkernel(k::RDKernel) = k
function rdkernel(k::Union{Symbol,AbstractString})
    s = kernelname(k)
    return s === :triangular ? Triangular() : s === :epanechnikov ? Epanechnikov() : Uniform()
end
kernelsymbol(k::RDKernel) = k isa Triangular ? :triangular : k isa Epanechnikov ? :epanechnikov : :uniform
kernelname(k::Union{Triangular,Epanechnikov,Uniform}) = kernelsymbol(k)

# ----------------------------------------------------------------------------------------
# Variance estimators

abstract type RDVariance end
struct NearestNeighbour <: RDVariance       # Abadie and Imbens' residuals from the nearest `matches` rows
    matches::Int
end
struct Heteroskedastic <: RDVariance        # HC0 to HC3
    k::Int
end
struct Clustered <: RDVariance              # CR1, CR2 (Bell and McCaffrey), CR3 (Pustejovsky and Tipton)
    k::Int
end

# From the keywords (rdrobust.ado, lines 60 to 153). Returns the estimator and the names Stata
# stores in e(vce_select) and e(vce_type).
function rdvariance(vce, clustered::Bool, clname::AbstractString, nnmatch::Integer)
    v = vce === nothing ? (clustered ? :cr1 : :nn) : Symbol(lowercase(String(vce)))
    v in (:nn, :hc0, :hc1, :hc2, :hc3, :cr1, :cr2, :cr3, :cluster, :nncluster) ||
        fail("vce = :$vce is not one of :nn, :hc0, :hc1, :hc2, :hc3, :cr1, :cr2 and :cr3")
    if v === :nncluster
        @warn "vce = :nncluster is not supported. Switching to vce = :cr1 (the default with clusters)."
        v = :cr1
    end
    if clustered
        if v === :nn
            @warn "vce = :nn does not take clusters. Switching to vce = :cr1 (the default with clusters)."
            v = :cr1
        elseif v === :hc0 || v === :cluster
            v = :cr1
        elseif v in (:hc1, :hc2, :hc3)
            cr = Symbol("cr", String(v)[end])
            @warn "vce = :$v with cluster = $clname is not a cluster option. Switching to vce = :$cr."
            v = cr
        end
    elseif v in (:cr1, :cr2, :cr3, :cluster)
        fail("vce = :$v needs a cluster variable (the keyword cluster)")
    end
    nnmatch > 0 || fail("nnmatch should be positive")
    est = v === :nn ? NearestNeighbour(Int(nnmatch)) :
          v in (:cr1, :cr2, :cr3) ? Clustered(parse(Int, String(v)[end])) :
          Heteroskedastic(parse(Int, String(v)[end]))
    return est, String(v), uppercase(String(v))
end

# ----------------------------------------------------------------------------------------
# The sides of the cutoff

"""
One side of the cutoff. Row i is the i-th nearest to the cutoff; rows at the same distance keep
their order in the input. `D` holds a column for each row: the outcome, then the treatment of a
fuzzy design, then the covariates.
"""
struct Side
    u::Vector{Float64}           # x - c
    a::Vector{Float64}           # |x - c|
    D::Matrix{Float64}           # columns of variables by rows: nvar × n
    fw::Vector{Float64}          # weights; empty without them
    cl::Vector{Int32}            # cluster of each row, numbered 1:G on this side; empty without clusters
    G::Int
    dups::Vector{Int32}          # the rows sharing this row's x
    dupsid::Vector{Int32}        # this row's place among them
    ndistinct::Vector{Int32}     # distinct values of x among rows 1:i
    rows::Vector{Int}            # each row's place in the input
end

Base.length(s::Side) = length(s.u)

# `sel`: the side's rows in the input, nearest the cutoff first.
function Side(inp::RDInput, sel::Vector{Int}, c::Float64)
    u = [inp.x[r] - c for r in sel]
    a = abs.(u)
    n = length(sel)
    nvar = 1 + (isempty(inp.t) ? 0 : 1) + size(inp.z, 2)
    D = Matrix{Float64}(undef, nvar, n)
    for (i, r) in enumerate(sel)
        D[1, i] = inp.y[r]
        j = 1
        isempty(inp.t) || (D[j += 1, i] = inp.t[r])
        for k in axes(inp.z, 2)
            D[j += 1, i] = inp.z[r, k]
        end
    end
    fw = isempty(inp.w) ? Float64[] : inp.w[sel]
    cl = Int32[]; G = 0
    if !isempty(inp.cl)
        raw = inp.cl[sel]
        levels = sort!(unique(raw))
        code = Dict(l => Int32(k) for (k, l) in enumerate(levels))
        cl = [code[v] for v in raw]
        G = length(levels)
    end
    dups = Vector{Int32}(undef, n); dupsid = Vector{Int32}(undef, n); nd = Vector{Int32}(undef, n)
    i = 1; distinct = 0
    while i <= n
        j = i
        while j < n && u[j+1] == u[i]
            j += 1
        end
        distinct += 1
        for k in i:j
            dups[k] = j - i + 1; dupsid[k] = k - i + 1; nd[k] = distinct
        end
        i = j + 1
    end
    return Side(u, a, D, fw, cl, G, dups, dupsid, nd, inp.rows[sel])
end

# The rows with positive weight under kernel k and bandwidth h: 1:n(h), found by bisection.
function window(s::Side, k::RDKernel, h::Float64)
    lo, hi = 0, length(s.a)                     # inside for rows ≤ lo; outside for rows > hi
    while lo < hi
        mid = (lo + hi + 1) >>> 1
        if inside(k, s.a[mid] / h)
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

distinctvalues(s::Side, n::Int) = n == 0 ? 0 : Int(s.ndistinct[n])

# The k-th distinct distance from the cutoff (k ≤ the number of distinct values).
function distinctdistance(s::Side, k::Int)
    i = searchsortedfirst(s.ndistinct, Int32(k))
    return s.a[i]
end

"""
The design: both sides of the cutoff, and what the selection of bandwidths reads from the whole
sample.
"""
struct RDDesign
    left::Side
    right::Side
    c::Float64
    dT::Int                      # 1 in a fuzzy design
    dZ::Int                      # number of covariates
    N::Int
    x_sd::Float64
    x_iq::Float64
    x_min::Float64
    x_max::Float64
    input::RDInput
end

function RDDesign(inp::RDInput, c::Float64)
    X = inp.x
    perm = sortperm(X)                                          # one sort serves both sides
    sorted = X[perm]
    nl = searchsortedfirst(sorted, c) - 1                       # rows left of the cutoff
    left, right = bothsides(() -> Side(inp, reverse(perm[1:nl]), c),     # x descending: nearest the cutoff first
                            () -> Side(inp, perm[nl+1:end], c), length(X))
    return RDDesign(left, right, c, isempty(inp.t) ? 0 : 1, size(inp.z, 2), length(X), sqrt(stata_var(X)),
                    stata_pctile(sorted, 75) - stata_pctile(sorted, 25), sorted[1], sorted[end], inp)
end

# The two sides of the cutoff are independent until their results combine. With more than one
# thread and enough rows, each runs in a task of its own; the results are the same either way.
const PARALLEL_ROWS = Ref(200_000)
function bothsides(f, g, n::Int)
    if Threads.nthreads() > 1 && n >= PARALLEL_ROWS[]
        t = Threads.@spawn g()
        a = f()
        return a, fetch(t)
    end
    return f(), g()
end
