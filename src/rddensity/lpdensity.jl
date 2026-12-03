# Local-polynomial density estimation, ported from lpdensity.ado and lpdensity_fn() in
# lpdensity 3.0.1 (lpdensity_fun.do), a Stata package by Matias D. Cattaneo, Michael Jansson and
# Xinwei Ma. It is free software under the GNU General Public License, version 3, and so is this
# port.

"""
    LPDensity

Result of [`lpdensity`](@ref), with the fields Stata leaves in `e()`: `N`, `p`, `q`, `v`,
`kernel`, `bwselect`, `scale`, `level` and `result`, the matrix with one row per grid point
and the columns `grid`, `bw`, `nh` (observations within the bandwidth), `f_p` and `f_q` (the
estimates from the fits of order `p` and `q`), `se_p`, `se_q`, `CI_l`, `CI_r` (the confidence
interval, robust bias-corrected when `q > p`) and the index of the grid point. When `q == p`,
`f_q` is `NaN` and `se_q` is 0, as in Stata. `ciuniform` says whether the interval is a uniform band.
"""
struct LPDensity
    N::Int
    p::Int
    q::Int
    v::Int
    kernel::Symbol
    bwselect::Symbol
    scale::Float64
    level::Float64
    ciuniform::Bool
    result::Matrix{Float64}
end

StatsAPI.nobs(r::LPDensity) = r.N

const LP_BWSELECT = (Symbol("mse-dpi"), Symbol("imse-dpi"), Symbol("mse-rot"), Symbol("imse-rot"))

"""
    lpdensity(table, x; kw...)
    lpdensity(x::AbstractVector; kw...)

Local-polynomial estimates of the density of `x` (or of its distribution function or a higher
derivative) at the points of a grid, with confidence intervals. A port of Stata's `lpdensity`
(lpdensity 3.0.1); observations whose `x` is missing, NaN or infinite are dropped. A grid point
with fewer distinct values within its bandwidth than the fit has coefficients (`q + 1`) is an
error that names it, where Stata returns numbers without meaning.

Keywords, as Stata's options:

- `grid`: the evaluation points, finite numbers (by default the 19 quantiles at 5, 10, ...,
  95 per cent);
- `bw`: the bandwidth, a positive number or one per grid point; by default chosen by
  [`lpbwdensity`](@ref) with `bwselect = :mse_dpi` (`:imse_dpi`, `:mse_rot`, `:imse_rot`);
- `p = 2` (0 to 7), the order of the fit; `q = p + 1`, the order for the robust confidence
  interval (`q = p` gives the conventional one); `v = 1`, the derivative of the distribution
  function estimated (0 the distribution function, 1 the density);
- `kernel = :triangular` (`:epanechnikov`, `:uniform`); `scale = 1`, a factor applied to the
  estimates and standard errors; `level = 95`;
- `ciuniform = false`: a uniform confidence band over the grid, whose critical value is
  simulated from `cisimul = 2000` draws of `rng` (Stata draws its own, so this value differs);
  a grid point given twice counts once;
- `masspoints = true`: adjust for repeated values; `regularize`, `nlocalmin`, `nuniquemin` and
  `stdvar` are passed to the bandwidth selector;
- `cweights`, `pweights`: weights of the distribution function and of the fit (columns of
  `table`, or vectors with the vector method), present and finite wherever `x` is, of one sign
  and not summing to zero.
"""
function lpdensity(table, x::Union{Symbol,AbstractString}; cweights = nothing, pweights = nothing, kw...)
    w(v) = v === nothing ? nothing : column(table, v)
    return lpdensity(column(table, x); cweights = w(cweights), pweights = w(pweights), kw...)
end

function lpdensity(x::AbstractVector; grid = nothing, bw = nothing, p::Integer = 2,
                   q::Integer = p + 1, v::Integer = 1, bwselect = :mse_dpi, kernel = :triangular,
                   scale::Real = 1, level::Real = 95, ciuniform::Bool = false,
                   cisimul::Integer = 2000, masspoints::Bool = true, regularize::Bool = true,
                   nlocalmin::Integer = 20 + p + 1, nuniquemin::Integer = 20 + p + 1,
                   stdvar::Bool = true, cweights = nothing, pweights = nothing,
                   rng::AbstractRNG = Random.default_rng())
    data, cw, pw = lp_sample(x, cweights, pweights)
    p, v = Int(p), Int(v)
    0 <= p <= 7 || fail("p(): has to be integer between 0 and 7")
    q = Int(q)
    p <= q <= 7 || fail("q(): has to be integer between $p and 7")
    0 <= v <= p || fail("v(): has to be integer between 0 and $p")
    bwselect = option_symbol(bwselect)
    bwselect in LP_BWSELECT || fail("bwselect(): incorrectly specified: options(mse-dpi, imse-dpi, mse-rot, imse-rot)")
    kernel = kernelname(kernel)
    (scale >= 0 && isfinite(scale)) || fail("scale(): incorrectly specified: should be between 0 and 1")
    0 < level < 100 || fail("level(): incorrectly specified: should be between 0 and 100")
    cisimul <= 0 && fail("cisimul(): incorrectly specified: should be strictly positive")
    nlocalmin = nlocalmin < 0 ? 20 + p + 1 : Int(nlocalmin)
    nuniquemin = nuniquemin < 0 ? 20 + p + 1 : Int(nuniquemin)
    grid = lp_grid(grid, data)

    L = LPSample(data, cw, pw, masspoints)
    if bw === nothing
        bws = lp_bandwidths(L, grid, p, v, bwselect, kernel, stdvar, regularize, nlocalmin, nuniquemin)
    else
        bws = bw isa Real ? fill(only(numbers(bw, "bw()")), length(grid)) : numbers(bw, "bw()")
        length(bws) == length(grid) || fail("bw(): has different length as grid()")
        all(>(0), bws) || fail("bw(): incorrectly specified: should be strictly positive")
        bwselect = Symbol("user provided")
    end
    result = lpdensity_fn(L, grid, bws, p, q, v, kernel, Float64(scale), 1 - level / 100, ciuniform,
                          Int(cisimul), rng, true)
    return LPDensity(length(data), p, q, v, kernel, bwselect, Float64(scale), Float64(level),
                     ciuniform, result)
end

# The numbers of an option, each of which has to be present and finite.
function numbers(values, name::String)
    out = Float64[]
    values isa Union{Missing,Nothing,AbstractString,Symbol} && fail("$name: has a missing or non-finite value")
    for value in values
        (value isa Real && isfinite(value)) || fail("$name: has a missing or non-finite value")
        push!(out, Float64(value))
    end
    return out
end

# The grid: as given, or the default; a grid point that is missing or not finite is an error.
function lp_grid(grid, data::Vector{Float64})
    grid = grid === nothing ? default_grid(data) : numbers(grid, "grid()")
    isempty(grid) && fail("grid(): has length 0")
    return grid
end

# The data and the two weights, without the observations whose x is missing (or not finite);
# lpdensity.ado requires the weights to be present wherever x is.
function lp_sample(x::AbstractVector, cweights, pweights)
    keep = present!(fill(true, length(x)), x)
    data = floats(x, keep)
    isempty(data) && fail("x has length 0")
    function weights(w, name)
        w === nothing && return ones(length(data))
        length(w) == length(x) || fail("$name(): has different length as x")
        all(i -> !keep[i] || present(w[i]), eachindex(keep, w)) ||
            fail("$name(): has missing or non-finite values where x is present")
        return floats(w, keep)
    end
    return data, weights(cweights, "cweights"), weights(pweights, "pweights")
end

# `pctile ..., nq(20)`: the quantiles at 5, 10, ..., 95 per cent.
default_grid(data::Vector{Float64}) = (s = sort(data); [stata_pctile(s, 5k) for k in 1:19])

# ----------------------------------------------------------------------------------------
# The sample, laid out once

# The data sorted, with what every fit reads: the weighted empirical distribution function Fn
# (with mass points, each run of equal values takes the value at its last observation), the
# fit weights Pw and the influence weights wn (Cw Pw), both scaled to sum to n, and the running
# sums of wn^2. The rows within h of a point g are one range of positions.
struct LPSample
    x::Vector{Float64}
    n::Int
    Fn::Vector{Float64}
    Pw::Vector{Float64}
    wn::Vector{Float64}
    W2::Vector{Float64}         # W2[i + 1] = sum(wn[1:i] .^ 2)
    mass::Bool
end

function LPSample(data::Vector{Float64}, Cw::Vector{Float64}, Pw::Vector{Float64}, mass::Bool)
    n = length(data)
    if issorted(data)                            # the arguments are read, never written
        x = data
    else
        ii = sortperm(data)
        x, Cw, Pw = data[ii], Cw[ii], Pw[ii]
    end
    wn = Cw .* Pw
    total = sum(wn)
    psum = sum(Pw)
    # The weights are used as shares: they must not sum to zero or differ in sign.
    (isfinite(total) && total != 0 && all(w -> w / total >= 0, wn)) ||
        fail("cweights(), pweights(): the weights should have one sign and not sum to zero")
    (isfinite(psum) && psum != 0 && all(w -> w / psum >= 0, Pw)) ||
        fail("pweights(): the weights should have one sign and not sum to zero")
    Fn = mata_runningsum(wn)
    Fn ./= total
    if mass                                      # the value at the last observation of each run
        j = n
        while j >= 1
            i = runstart(x, j, 1)
            for k in i:j-1
                Fn[k] = Fn[j]
            end
            j = i - 1
        end
    end
    @. wn = wn / total * n
    W2 = zeros(n + 1)
    for i in 1:n
        W2[i+1] = W2[i] + wn[i]^2
    end
    return LPSample(x, n, Fn, Pw ./ psum .* n, wn, W2, mass)
end

# The same sample with x replaced by (x - center) / scale.
standardised(L::LPSample, center::Float64, scale::Float64) =
    LPSample((L.x .- center) ./ scale, L.n, L.Fn, L.Pw, L.wn, L.W2, L.mass)

# The positions with abs(x - g) <= h (lo > hi when there are none).
function lpwindow(L::LPSample, g::Float64, h::Float64)
    x = L.x
    lo = first_true(i -> x[i] >= g || abs(x[i] - g) <= h, 1, L.n)
    hi = first_true(i -> x[i] > g && abs(x[i] - g) > h, 1, L.n) - 1
    return lo, hi
end

# The k-th smallest distance from g to an observation, or to a distinct value (k cut to the
# number there is), walking outwards from g.
function kthnearest(L::LPSample, g::Float64, k::Int, distinct::Bool)
    x, n = L.x, L.n
    right = first_true(i -> x[i] >= g, 1, n)        # the nearest at or above g
    left = right - 1
    d = 0.0
    for _ in 1:k
        dl = left >= 1 ? abs(x[left] - g) : Inf
        dr = right <= n ? abs(x[right] - g) : Inf
        (isinf(dl) && isinf(dr)) && break
        if dl <= dr
            d = dl
            left = distinct ? runstart(x, left, 1) - 1 : left - 1
        else
            d = dr
            right = distinct ? runend(x, right, n) + 1 : right + 1
        end
    end
    return d
end

# ----------------------------------------------------------------------------------------
# Fits

# The responses of a fit, summed over a run of positions i..j with the weights Pw (P is the
# run's sum of Pw, r its distance from the grid point in bandwidths): a tuple, one per
# right-hand side. The distribution function Fn:
struct FnResponse
    Fn::Vector{Float64}
    Pw::Vector{Float64}
    mass::Bool
end
FnResponse(L::LPSample) = FnResponse(L.Fn, L.Pw, L.mass)
responses(::FnResponse) = 1
@inline function (f::FnResponse)(i::Int, j::Int, r::Float64, P::Float64)
    @inbounds begin
        f.mass && return (P * f.Fn[j],)
        s = 0.0
        for k in i:j
            s += f.Pw[k] * f.Fn[k]
        end
        return (s,)
    end
end

# and the powers r^k and r^(k+1), whose projections on a fit's polynomials are the constants of
# its bias.
struct PowerResponses
    k::Int
end
responses(::PowerResponses) = 2
@inline (f::PowerResponses)(i::Int, j::Int, r::Float64, P::Float64) = (y = r^f.k * P; (y, y * r))

# The rows of positions lo..hi of the fit at g within h, fed to an accumulator with the weights
# K(|r|) Pw. Returns the number of distinct values with a positive weight.
function lp_rows!(acc, L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, B::Basis, K::Int,
                  kern::RDKernel, response::F) where {F}
    φ = zeros(K)
    x, Pw = L.x, L.Pw
    distinct = 0
    i = lo
    @inbounds while i <= hi
        j = runend(x, i, hi)
        r = (x[i] - g) / h
        w = kernelweight(kern, abs(r))
        P = 0.0
        for k in i:j
            P += Pw[k]
        end
        distinct += w * P > 0
        basis!(φ, B, r, K)
        add!(acc, φ, K, w * P, map(y -> w * y, response(i, j, r, P)))
        i = j + 1
    end
    return distinct
end

# The weighted least-squares fit of order K - 1 in r = (x - g) / h over positions lo..hi, with
# one right-hand side per response: the solution and the basis, which spans the grid point and
# the rows of the window; `nothing` when the rows do not determine the fit.
function lp_solve(L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, K::Int, kern::RDKernel, response::F) where {F}
    lo <= hi || return nothing
    B = Basis(twosided(kern), min((L.x[lo] - g) / h, 0.0), max((L.x[hi] - g) / h, 0.0))
    M = responses(response)
    sums = GramSums(K, M)
    lp_rows!(sums, L, lo, hi, g, h, B, K, kern, response) >= K || return nothing
    sol = solution(sums)
    if sol === nothing
        rows = Rotations(K, M)
        lp_rows!(rows, L, lo, hi, g, h, B, K, kern, response)
        sol = solution(rows, sums)
        sol === nothing && return nothing
    end
    return sol, B
end

# What the window of a fit without a solution holds: the distinct values with a positive weight.
function lp_distinct(L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, kern::RDKernel)
    distinct = 0
    i = lo
    while i <= hi
        j = runend(L.x, i, hi)
        distinct += kernelweight(kern, abs((L.x[i] - g) / h)) * sum(view(L.Pw, i:j)) > 0
        i = j + 1
    end
    return distinct
end

# The error of a fit that has no solution.
function lp_error(L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, order::Int, kern::RDKernel)
    distinct = lp_distinct(L, lo, hi, g, h, kern)
    distinct < order + 1 &&
        fail("lpdensity: not enough distinct values near the grid point $g: a fit of order $order needs $(order + 1) " *
             "with a positive kernel weight within the bandwidth $h, and there " *
             (distinct == 1 ? "is 1. " : "are $distinct. ") * "Widen bw() or move the grid point.")
    fail("lpdensity: the observations within the bandwidth $h of the grid point $g do not determine a fit of " *
         "order $order. Widen bw() or move the grid point.")
end

# The influence of each observation on a fit's estimate, as lpdensity_fn's G and iff: for
# observation i, kappa wn_i s(i), with s(i) the sum of the scores z of the rows at or above i
# (the runs, with mass points) less sum(z Fn). Below the window s is constant (every score is
# above), and above it too (none is). `variance` is sum(iff .^ 2) / n. For the covariances of a
# uniform band the influences within the window are kept: `sw` holds s(i) wn_i, and `Q` the
# running sums of s(i) wn_i^2, so that the part of a sum where another fit's influence is
# constant costs nothing.
struct Influence
    lo::Int
    hi::Int
    kappa::Float64
    below::Float64
    above::Float64
    variance::Float64
    sw::Vector{Float64}
    Q::Vector{Float64}          # Q[m + 1] = sum(sw[1:m] .* wn[lo:lo+m-1])
end

function influence(L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, K::Int, kern::RDKernel, B::Basis,
                   gvec::Vector{Float64}, kappa::Float64, keep::Bool)
    x, Pw, Fn, wn, W2 = L.x, L.Pw, L.Fn, L.wn, L.W2
    len = max(hi - lo + 1, 0)
    sw = Vector{Float64}(undef, keep ? len : 0)
    φ = zeros(K)
    tail = 0.0                  # the sum of the scores of the rows at or above the current one
    F = 0.0
    m1 = m2 = 0.0               # the sums of tail wn^2 and tail^2 wn^2 over the window
    j = hi
    @inbounds while j >= lo
        i = runstart(x, j, lo)
        r = (x[j] - g) / h
        basis!(φ, B, r, K)
        u = 0.0
        for k in 1:K
            u += φ[k] * gvec[k]
        end
        u *= kernelweight(kern, abs(r))
        if L.mass
            P = 0.0
            for k in i:j
                P += Pw[k]
            end
            tail += u * P
            F += u * P * Fn[j]
            d = W2[j+1] - W2[i]
            m1 += tail * d
            m2 += tail * tail * d
            if keep
                for k in i:j
                    sw[k-lo+1] = tail * wn[k]
                end
            end
        else
            for k in j:-1:i
                tail += u * Pw[k]
                F += u * Pw[k] * Fn[k]
                w2 = wn[k] * wn[k]
                m1 += tail * w2
                m2 += tail * tail * w2
                keep && (sw[k-lo+1] = tail * wn[k])
            end
        end
        j = i - 1
    end
    below, above = tail - F, -F
    total = below^2 * W2[lo] + (m2 - 2 * F * m1 + F^2 * (W2[hi+1] - W2[lo])) + above^2 * (W2[L.n+1] - W2[hi+1])
    Q = Vector{Float64}(undef, keep ? len + 1 : 0)
    if keep
        Q[1] = 0.0
        @inbounds for m in 1:len
            sw[m] -= F * wn[lo+m-1]
            Q[m+1] = Q[m] + sw[m] * wn[lo+m-1]
        end
    end
    return Influence(lo, hi, kappa, below, above, kappa^2 * total / L.n, sw, Q)
end

@inline function sort4(a::Int, b::Int, c::Int, d::Int)
    a, b = minmax(a, b)
    c, d = minmax(c, d)
    a, c = minmax(a, c)
    b, d = minmax(b, d)
    b, c = minmax(b, c)
    return a, b, c, d
end

# sum(iff_a .* iff_b) / n: the covariance of two estimates whose influences were kept. The
# ends of the two windows cut the sample into at most five stretches. Where both influences
# are constant times wn_i the sum comes from the running sums of wn^2; where one is, from the
# other's running sums; only where the windows overlap is it summed row by row.
function influence_cov(a::Influence, b::Influence, L::LPSample)
    W2 = L.W2
    cuts = (1, sort4(a.lo, a.hi + 1, b.lo, b.hi + 1)..., L.n + 1)
    total = 0.0
    @inbounds for k in 1:5
        u, v = cuts[k], cuts[k+1] - 1
        u <= v || continue
        ina = a.lo <= u && v <= a.hi
        inb = b.lo <= u && v <= b.hi
        if ina && inb
            oa, ob = u - a.lo, u - b.lo
            s = 0.0
            @simd for i in 1:v-u+1
                s += a.sw[oa+i] * b.sw[ob+i]
            end
            total += s
        elseif ina
            total += (u < b.lo ? b.below : b.above) * (a.Q[v-a.lo+2] - a.Q[u-a.lo+1])
        elseif inb
            total += (u < a.lo ? a.below : a.above) * (b.Q[v-b.lo+2] - b.Q[u-b.lo+1])
        else
            total += (u < a.lo ? a.below : a.above) * (u < b.lo ? b.below : b.above) * (W2[v+1] - W2[u])
        end
    end
    return a.kappa * b.kappa * total / L.n
end

# One fit of order k at grid point g: the estimate of the v-th derivative and its influence;
# `nothing` when the rows of the window do not determine the fit.
function lp_fit(L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, k::Int, v::Int, kern::RDKernel, keep::Bool)
    K = k + 1
    fit = lp_solve(L, lo, hi, g, h, K, kern, FnResponse(L))
    fit === nothing && return nothing
    sol, B = fit
    a = taylor(B, K, v)
    est = factorial(v) * dot(a, view(sol.coef, :, 1)) / h^v
    kappa = factorial(v) / sqrt(L.n * h^(2v))
    return est, influence(L, lo, hi, g, h, K, kern, B, functional(sol, a), kappa, keep)
end

# lpdensity_fn(): the estimates at each grid point, their standard errors from the influence
# functions and, for a uniform band, their correlation across the grid. A grid point whose
# window does not determine a fit is an error when `strict` (lpdensity, whose grid and
# bandwidths the user chose); otherwise (the plot of rddensity, whose grid follows the range of
# the data and may end where the observations are few) its estimates are NaN and a warning
# names it.
function lpdensity_fn(L::LPSample, grid::Vector{Float64}, bw::Vector{Float64}, p::Int, q::Int, v::Int,
                      kernel::Symbol, scale::Float64, size::Float64, ciuniform::Bool, cisimul::Int,
                      rng::AbstractRNG, strict::Bool)
    return lpdensity_fn(L, grid, bw, p, q, v, rdkernel(kernel), scale, size, ciuniform, cisimul, rng, strict)
end

function lpdensity_fn(L::LPSample, grid::Vector{Float64}, bw::Vector{Float64}, p::Int, q::Int, v::Int,
                      kern::RDKernel, scale::Float64, size::Float64, ciuniform::Bool, cisimul::Int,
                      rng::AbstractRNG, strict::Bool)
    ng = length(grid)
    Result = fill(NaN, ng, 10)
    band = Vector{Union{Nothing,Influence}}(nothing, ng)     # the influences of a uniform band's estimates
    undetermined = Float64[]
    for j in 1:ng
        lo, hi = lpwindow(L, grid[j], bw[j])
        Result[j, 1] = grid[j]
        Result[j, 2] = bw[j]
        Result[j, 3] = max(hi - lo + 1, 0)
        Result[j, 10] = j
        fit = lp_fit(L, lo, hi, grid[j], bw[j], p, v, kern, ciuniform && q == p)
        if fit === nothing
            strict && lp_error(L, lo, hi, grid[j], bw[j], p, kern)
            push!(undetermined, grid[j])
            continue
        end
        Result[j, 4] = fit[1]
        Result[j, 6] = sqrt(abs(fit[2].variance))
        Result[j, 7] = 0.0                                   # Stata: 0 when q == p
        if q > p
            fit = lp_fit(L, lo, hi, grid[j], bw[j], q, v, kern, ciuniform)
            if fit === nothing
                strict && lp_error(L, lo, hi, grid[j], bw[j], q, kern)
                Result[j, 7] = NaN
                push!(undetermined, grid[j])
                continue
            end
            Result[j, 5] = fit[1]
            Result[j, 7] = sqrt(abs(fit[2].variance))
        end
        ciuniform && (band[j] = fit[2])
    end
    isempty(undetermined) ||
        @warn "rdplotdensity: too few distinct values within the bandwidth at the grid point" *
              (length(undetermined) == 1 ? " " : "s ") * join(undetermined, ", ") * "; the estimates or " *
              "confidence intervals there are not determined (NaN). Narrow plot_range() to leave them out."
    critVal = ciuniform ? uniform_critical(band, L, grid, bw, size, cisimul, rng) : norminvcdf(1 - size / 2)
    Result[:, 4:7] .*= scale
    est, se = q > p ? (5, 7) : (4, 6)
    Result[:, 8] = Result[:, est] .- critVal .* Result[:, se]
    Result[:, 9] = Result[:, est] .+ critVal .* Result[:, se]
    return Result
end

# The critical value of a uniform band: the (1 - size) quantile of the largest |t| over the
# grid, simulated from the correlations of the estimates. Grid points that repeat an earlier
# one (the same point and bandwidth) are the same estimate and enter once, and an estimate
# that is not determined or has no variance has no t; none of these changes the largest |t|.
# Only the pairs below the diagonal are computed. A correlation matrix that is singular for
# another reason (estimates that are exact combinations of each other) is drawn from through
# its eigenvectors.
function uniform_critical(band::Vector{Union{Nothing,Influence}}, L::LPSample, grid::Vector{Float64},
                          bw::Vector{Float64}, size::Float64, cisimul::Int, rng::AbstractRNG)
    seen = Set{Tuple{Float64,Float64}}()
    points = Influence[]
    for j in eachindex(band)
        a = band[j]
        (a === nothing || !(a.variance > 0) || (grid[j], bw[j]) in seen) && continue
        push!(seen, (grid[j], bw[j]))
        push!(points, a)
    end
    m = length(points)
    m == 0 && return norminvcdf(1 - size / 2)
    Corr = Matrix{Float64}(I, m, m)
    for b in 1:m, a in b+1:m
        Corr[a, b] = influence_cov(points[a], points[b], L) / sqrt(points[a].variance * points[b].variance)
    end
    F = cholesky(Symmetric(Corr, :L); check = false)
    if issuccess(F)
        draws = F.L * randn(rng, m, cisimul)
    else
        E = eigen(Symmetric(Corr, :L))
        draws = (E.vectors * Diagonal(sqrt.(max.(E.values, 0.0)))) * randn(rng, m, cisimul)
    end
    return mata_quantile(sort!(vec(maximum(abs, draws; dims = 1))), 1 - size)
end
