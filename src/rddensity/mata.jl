# Mata's building blocks as rddensity 3.0 (rddensity_fun.do) and lpdensity 3.0.1
# (lpdensity_fun.do) use them. Both are Stata packages by Matias D. Cattaneo, Michael Jansson
# and Xinwei Ma, free software under the GNU General Public License, version 3; so is this port.

# Mata's runningsum(), adding from the first element on.
function mata_runningsum(x::AbstractVector{T}) where {T<:Real}
    out = similar(x)
    s = zero(T)
    for i in eachindex(x)
        out[i] = (s += x[i])
    end
    return out
end

# Mata's invsym(): the inverse of a symmetric matrix, here by sweeping its pivots in order. A
# pivot that is not positive, or is below 1e-13 of its diagonal element, leaves its row and
# column at zero. Only the small matrices of kernel constants reach it (the plug-in variance
# and the bias of the restricted model, lpbwdensity's rule of thumb), which have full rank; a
# fit's Gram matrix does not (basis.jl). On a singular matrix it is not Mata's invsym(), which
# chooses the rows it drops otherwise.
function mata_invsym(A::AbstractMatrix{T}) where {T<:Real}
    n = size(A, 1)
    S = Matrix{T}(Symmetric(A, :L))
    for k in 1:n
        d = S[k, k]
        if !(d > 1e-13 * abs(A[k, k]))
            S[k, :] .= 0
            S[:, k] .= 0
            continue
        end
        for j in 1:n, i in 1:n
            (i == k || j == k) && continue
            S[i, j] -= S[i, k] * S[k, j] / d
        end
        for i in 1:n
            i == k && continue
            S[i, k] /= d
            S[k, i] /= d
        end
        S[k, k] = -1 / d
    end
    return rmul!(S, -one(T))
end

# Mata's arithmetic, where an impossible result is missing (NaN here) rather than an error or
# an infinity.
mata_pow(x::Real, y::Real) = (isnan(x) || (x < 0 && !isinteger(y)) || (x == 0 && y < 0)) ? NaN : float(x)^y
mata_div(a::Real, b::Real) = b == 0 ? NaN : a / b
mata_sqrt(x::Real) = x < 0 ? NaN : sqrt(float(x))

# The value a number keeps when Stata stores it in a local macro (`local h = ...`): 16 decimal
# places below one, 16 significant digits above, and 12 significant digits in exponent form for
# very small or very large numbers. The ado-files pass bandwidths, ranges and scales this way;
# the rounding matters when a bandwidth lies within a rounding error of an observation.
function stata_macro(x::Real)
    x = Float64(x)
    (x == 0 || !isfinite(x)) && return x
    a = abs(x)
    s = a < 1e-5 || a >= 1e16 ? @sprintf("%.11e", x) : a < 1 ? @sprintf("%.16f", x) : @sprintf("%.16g", x)
    return parse(Float64, s)
end

# A value stored in a Stata variable of the given precision: a float variable keeps a Float32.
stata_store(x::Real, precision::Symbol) = precision === :single ? oftype(float(x), Float32(x)) : float(x)
stata_store(x::AbstractVector, precision::Symbol) = [stata_store(v, precision) for v in x]

# The empirical quantile of rddensity_quantile() and lpdensity_quantile(): the ceil(p n)-th
# smallest value, kept between the first and the last.
function mata_quantile(sorted::AbstractVector{Float64}, p::Real)
    n = length(sorted)
    q = clamp(ceil(Int, p * n), 1, n)
    return sorted[q]
end

# Mata's rangen(a, b, n): n points from a to b in n - 1 equal steps, the last exactly b.
function mata_rangen(a::Real, b::Real, n::Integer)
    n <= 0 && return Float64[]
    n == 1 && return [Float64(a)]
    step = (b - a) / (n - 1)
    out = [a + (i - 1) * step for i in 1:n]
    out[n] = b
    return out
end

# The choice of an option given as a symbol or string, in Stata's spelling: lower case, and
# `_` read as `-` (bwselect = :mse_dpi is "mse-dpi").
option_symbol(x::Union{Symbol,AbstractString}) = Symbol(replace(lowercase(String(x)), '_' => '-'))
