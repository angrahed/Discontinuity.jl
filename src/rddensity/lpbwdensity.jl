# Bandwidth selection for local-polynomial density estimation, ported from lpbwdensity.ado and
# lpdensity_bwROT(), _bwIROT(), _bwMSE(), _bwIMSE(), _normDgp() and _optFunc() in lpdensity
# 3.0.1 (lpdensity_fun.do), a Stata package by Matias D. Cattaneo, Michael Jansson and Xinwei Ma.
# It is free software under the GNU General Public License, version 3, and so is this port.

"""
    LPBwDensity

Result of [`lpbwdensity`](@ref), with the fields Stata leaves in `e()`: `N`, `p`, `v`, `kernel`,
`bwselect` and `result`, the matrix with one row per grid point and the columns `grid`, `bw`,
`nh` (observations within the bandwidth) and the index of the grid point.
"""
struct LPBwDensity
    N::Int
    p::Int
    v::Int
    kernel::Symbol
    bwselect::Symbol
    result::Matrix{Float64}
end

StatsAPI.nobs(r::LPBwDensity) = r.N

"""
    lpbwdensity(table, x; kw...)
    lpbwdensity(x::AbstractVector; kw...)

Bandwidths for [`lpdensity`](@ref) at the points of a grid. A port of Stata's `lpbwdensity`
(lpdensity 3.0.1); observations whose `x` is missing, NaN or infinite are dropped. Where the
data have too few distinct values for the preliminary fits of a grid point, a warning says so
and its bandwidth comes from the regularisation alone.

Keywords, as Stata's options: `grid` (by default the 19 quantiles at 5, ..., 95 per cent),
`p = 2`, `v = 1`, `bwselect = :mse_dpi` (`:imse_dpi`, `:mse_rot`, `:imse_rot`; the integrated
ones give one bandwidth for the whole grid), `kernel = :triangular`, `regularize = true`,
`nlocalmin = 20 + p + 1`, `nuniquemin = 20 + p + 1`, `masspoints = true`, `stdvar = true`,
`cweights` and `pweights`.

Stata minimises each criterion with `optimize()`, which stops when an absolute bound on the
scaled gradient is met; its bandwidths lie within about 1e-4 of the minimum for a density and
a few per cent for a distribution function (`v = 0`). Here the minimum is found as the root of
the criterion's derivative. With `stdvar = false` Stata's dpi selectors are wrong (their
preliminary steps standardise the data in place); here the bandwidths are the same with and
without `stdvar`, as they should be.
"""
function lpbwdensity(table, x::Union{Symbol,AbstractString}; cweights = nothing, pweights = nothing, kw...)
    w(v) = v === nothing ? nothing : column(table, v)
    return lpbwdensity(column(table, x); cweights = w(cweights), pweights = w(pweights), kw...)
end

function lpbwdensity(x::AbstractVector; grid = nothing, p::Integer = 2, v::Integer = 1,
                     bwselect = :mse_dpi, kernel = :triangular, regularize::Bool = true,
                     nlocalmin::Integer = 20 + p + 1, nuniquemin::Integer = 20 + p + 1,
                     masspoints::Bool = true, stdvar::Bool = true, cweights = nothing,
                     pweights = nothing)
    data, cw, pw = lp_sample(x, cweights, pweights)
    p, v = Int(p), Int(v)
    0 <= p <= 7 || fail("p(): has to be integer between 0 and 7")
    0 <= v <= p || fail("v(): has to be integer between 0 and $p")
    bwselect = option_symbol(bwselect)
    bwselect in LP_BWSELECT || fail("bwselect(): incorrectly specified: options(mse-dpi, imse-dpi, mse-rot, imse-rot)")
    kernel = kernelname(kernel)
    nlocalmin = nlocalmin < 0 ? 20 + p + 1 : Int(nlocalmin)
    nuniquemin = nuniquemin < 0 ? 20 + p + 1 : Int(nuniquemin)
    grid = lp_grid(grid, data)
    L = LPSample(data, cw, pw, masspoints)
    bw = lp_bandwidths(L, grid, p, v, bwselect, kernel, stdvar, regularize, nlocalmin, nuniquemin)
    nh = [max(-(reverse(lpwindow(L, grid[j], bw[j]))...) + 1, 0) for j in eachindex(grid)]
    return LPBwDensity(length(data), p, v, kernel, bwselect, [grid bw nh 1:length(grid)])
end

# lpbwdensity.ado's Mata block: the bandwidth at each grid point. A bandwidth that is not a
# positive number (data with a single value, or a criterion the data do not determine with the
# regularisation off) is an error.
function lp_bandwidths(L::LPSample, grid, p, v, bwselect, kernel, stdvar, regularize, nlocalmin, nuniquemin)
    L.x[1] < L.x[L.n] || fail("lpbwdensity: x takes a single value, and no bandwidth can be chosen")
    bw = lp_selected(L, grid, p, v, bwselect, rdkernel(kernel), stdvar, regularize, nlocalmin, nuniquemin)
    for j in eachindex(bw)
        (isfinite(bw[j]) && bw[j] > 0) ||
            fail("lpbwdensity: the data do not determine a bandwidth at the grid point $(grid[j])" *
                 (regularize ? "." : "; leave regularize on, or give bw()."))
    end
    return bw
end

function lp_selected(L::LPSample, grid, p, v, bwselect, kern::RDKernel, stdvar, regularize, nlocalmin, nuniquemin)
    args = (L, grid, p, v, kern, stdvar, regularize, nlocalmin, nuniquemin)
    bwselect === Symbol("mse-dpi") && return bw_dpi(args...; integrated = false)
    bwselect === Symbol("imse-dpi") && return fill(bw_dpi(args...; integrated = true), length(grid))
    bwselect === Symbol("mse-rot") && return bw_rot(args...; integrated = false)
    return fill(bw_rot(args...; integrated = true), length(grid))
end

# With stdVar, the data and the grid standardised; the scale comes back to undo it.
function lp_prepare(L::LPSample, grid, stdVar::Bool)
    stdVar || return L, Float64.(grid), 1.0
    center = sum(L.x) / L.n
    scale = sqrt(stata_var(L.x))
    return standardised(L, center, scale), (grid .- center) ./ scale, scale
end

# lpdensity_normDgp(): the v-th derivative of the normal distribution function at y.
function lpdensity_normdgp(y::Float64, v::Int, mu::Float64, sigma::Float64)
    x = (y - mu) / sigma
    v == 0 && return normcdf(x)
    if v == 1
        H = 1.0
    elseif v == 2
        H = x
    else
        t = zeros(v)
        t[1] = 1
        t[2] = x
        for j in 3:v
            t[j] = x * t[j-1] - (j - 2) * t[j-2]
        end
        H = t[v]
    end
    return H * (-1)^(v + 1) * normpdf(x) / sigma^v
end

# lpdensity_bwROT() and lpdensity_bwIROT(): the bandwidth that minimises the (integrated) mean
# squared error when the data are normal, with the mean and variance estimated.
function bw_rot(L::LPSample, grid, p, v, kern::RDKernel, stdVar, regularize, nLocalMin, nUniqueMin;
                integrated::Bool)
    Ls, grid, scale = lp_prepare(L, grid, stdVar)
    A, B, C = rot_terms(Ls, grid, p, v, kern)
    return bw_choose(A, B, C, p, v, Ls, grid, regularize, nLocalMin, nUniqueMin, integrated) .* scale
end

# The terms of the criterion of lpdensity_bwROT(): A and B, the bias of the normal reference
# model at each grid point (without the rate), and C, the variance.
function rot_terms(L::LPSample, grid, p, v, kern::RDKernel)
    n, x, wn = L.n, L.x, L.wn
    kernel = kernelsymbol(kern)
    W = sum(wn)
    mean_hat = sum(x[i] * wn[i] for i in 1:n) / W
    sd_hat = sqrt(sum(wn[i] * (x[i] - mean_hat)^2 for i in 1:n) / W)
    dgp(g, k) = lpdensity_normdgp(g, k, mean_hat, sd_hat)
    A = [dgp(g, p + 1) / factorial(p + 1) * factorial(v) for g in grid]
    B = [dgp(g, p + 2) / factorial(p + 2) * factorial(v) + a * dgp(g, 2) / dgp(g, 1) for (g, a) in zip(grid, A)]
    k = 1:p+1
    S_inv = mata_invsym(LP_S[kernel][k, k])
    A .*= (S_inv*LP_C[kernel][k, p+2])[v+1]
    B .*= (S_inv*LP_C[kernel][k, p+3])[v+1]
    if v > 0
        sd = [factorial(v) * sqrt(dgp(g, 1) / n) for g in grid] .* sqrt(abs((S_inv*LP_G[kernel][k, k]*S_inv)[v+1, v+1]))
    else
        sd = [factorial(v) * sqrt(dgp(g, 0) * (1 - dgp(g, 0)) / dgp(g, 1) / (0.5 * n^2)) for g in grid] .*
             sqrt(abs((S_inv*LP_T[kernel][k, k]*S_inv)[v+1, v+1]))
    end
    return A, B, sd .^ 2
end

# Mata's max() and min() skip a missing value: a bandwidth the criterion leaves undetermined
# takes the bound it is compared with.
widest(h::Float64, bound::Float64) = isnan(h) ? bound : max(h, bound)
narrowest(h::Float64, bound::Float64) = isnan(h) ? bound : min(h, bound)

# The end of all four selectors: minimise the criterion at each grid point (or its sum over the
# grid when integrated), widen the bandwidth to hold at least nLocalMin observations and
# nUniqueMin distinct values, and keep it within the range of the data.
function bw_choose(A, B, C, p, v, L::LPSample, grid, regularize, nLocalMin, nUniqueMin, integrated)
    lo, hi = L.x[1], L.x[L.n]
    function widen(h, g)
        regularize || return h
        nLocalMin > 0 && (h = widest(h, kthnearest(L, g, nLocalMin, false)))
        nUniqueMin > 0 && (h = widest(h, kthnearest(L, g, nUniqueMin, true)))
        return h
    end
    if integrated
        h = foldl(widen, grid; init = minimise_mse(A, B, C, p, v))
        return narrowest(h, max(abs(hi - minimum(grid)), abs(lo - maximum(grid))))
    end
    return [narrowest(widen(minimise_mse(A[j:j], B[j:j], C[j:j], p, v), grid[j]), max(abs(lo - grid[j]), abs(hi - grid[j])))
            for j in eachindex(grid)]
end

# lpdensity_bwMSE() and lpdensity_bwIMSE(): the bandwidth that minimises the estimated
# (integrated) mean squared error, with preliminary rule-of-thumb bandwidths for the higher
# derivatives and for the constants of the bias and the variance.
function bw_dpi(L::LPSample, grid, p, v, kern::RDKernel, stdVar, regularize, nLocalMin, nUniqueMin;
                integrated::Bool)
    Ls, grid, scale = lp_prepare(L, grid, stdVar)
    A, B, C = dpi_terms(Ls, grid, p, v, kern)
    missing_terms = count(j -> isnan(A[j]) || isnan(B[j]) || isnan(C[j]), eachindex(A))
    missing_terms > 0 &&
        @warn "lpbwdensity: too few distinct values within the preliminary bandwidths at $missing_terms of " *
              "$(length(A)) grid points; the bias and variance there are not estimated" *
              (regularize ? ", and the bandwidths that need them come from the regularisation alone." : ".")
    return bw_choose(A, B, C, p, v, Ls, grid, regularize, nLocalMin, nUniqueMin, integrated) .* scale
end

# The terms of the criterion of lpdensity_bwMSE(): the estimated bias (A and B: the derivatives
# of order p + 1 and p + 2 times their constants) and variance (C) at each grid point; NaN at a
# grid point where a preliminary fit has too few distinct values within its bandwidth.
function dpi_terms(L::LPSample, grid, p, v, kern::RDKernel)
    n = L.n
    ng = length(grid)

    # Preliminary bandwidths: for the density (h1), and for the derivatives p + 1 and p + 2.
    # In Mata, lpdensity_bwIROT() standardises its data and grid arguments in place, and so the
    # caller's: with nostdvar, bwMSE then works on standardised data with h1 in the original
    # units and returns a bandwidth in neither. Here the rule of thumb works on its own
    # standardised copy, one for the three bandwidths.
    Lr, gridr, scale = lp_prepare(L, grid, true)
    irot(pp, vv) = bw_choose(rot_terms(Lr, gridr, pp, vv, kern)..., pp, vv, Lr, gridr, true, 20 + pp + 1, 20 + pp + 1, true) * scale
    h1 = irot(2, 1)
    hp1 = irot(p + 2, p + 1)
    hp2 = irot(p + 3, p + 2)

    A, B, C = fill(NaN, ng), fill(NaN, ng), fill(NaN, ng)
    K = p + 1
    for (j, g) in enumerate(grid)
        # The constants of the bias and the variance, from the fit of order p within h1: the
        # projections of r^(p+1) and r^(p+2) on the fit's polynomials, and the variance of the
        # v-th coefficient.
        lo, hi = lpwindow(L, g, h1)
        fit = lp_solve(L, lo, hi, g, h1, K, kern, PowerResponses(p + 1))
        fit === nothing && continue
        sol, Bs = fit
        a = taylor(Bs, K, v)
        gvec = functional(sol, a)
        if v == 0
            V = n * weighted_square(L, lo, hi, g, h1, K, kern, Bs, gvec)
            share = min(max((first_true(i -> L.x[i] > g, 1, n) - 1) / n, 1 / n), 1 - 1 / n)
            c3 = sqrt(V / (0.5 * n^2) * h1 * share * (1 - share))
        else
            V = influence(L, lo, hi, g, h1, K, kern, Bs, gvec, 1.0, false).variance
            c3 = factorial(v) * sqrt(abs(V) / (n * h1))
        end
        # The derivatives of order p + 1 and p + 2 of the distribution function.
        A[j] = derivative_fit(L, g, hp1, p + 2, kern) * factorial(v) * dot(a, view(sol.coef, :, 1))
        B[j] = derivative_fit(L, g, hp2, p + 3, kern) * factorial(v) * dot(a, view(sol.coef, :, 2))
        C[j] = c3^2
    end
    return A, B, C
end

# sum(W^2 P (φ' gvec)^2) over the window's runs: with the fit's Gram matrix M, a' M^-1 M2 M^-1 a
# where M2 has the squared kernel weights.
function weighted_square(L::LPSample, lo::Int, hi::Int, g::Float64, h::Float64, K::Int, kern::RDKernel, B::Basis,
                         gvec::Vector{Float64})
    φ = zeros(K)
    total = 0.0
    i = lo
    while i <= hi
        j = runend(L.x, i, hi)
        r = (L.x[i] - g) / h
        w = kernelweight(kern, abs(r))
        P = sum(view(L.Pw, i:j))
        total += w^2 * P * dot(basis!(φ, B, r, K), gvec)^2
        i = j + 1
    end
    return total
end

# lpdensity_bwMSE: the coefficient of the highest power in a local fit of the distribution
# function with k + 1 terms within h, scaled to the derivative of order k - 1 (over its
# factorial); NaN when the rows within h do not determine the fit.
function derivative_fit(L::LPSample, g::Float64, h::Float64, k::Int, kern::RDKernel)
    lo, hi = lpwindow(L, g, h)
    fit = lp_solve(L, lo, hi, g, h, k + 1, kern, FnResponse(L))
    fit === nothing && return NaN
    sol, B = fit
    return dot(taylor(B, k + 1, k - 1), view(sol.coef, :, 1)) / h^(k - 1)
end

# lpdensity_optFunc(): the criterion sum(h^(2p+2-2v) (A + h B)^2) + sum(C) / h^m, with
# m = 2v - 1 (1 when v = 0), over the grid points (one for the pointwise selectors).
function mse_criterion(h, A, B, C, p, v)
    m = v > 0 ? 2v - 1 : 1
    return sum(h^(2p + 2 - 2v) .* (A .+ h .* B) .^ 2) + sum(C) / h^m
end

# Stata minimises the criterion with optimize(): Newton-Raphson from h = 1e-8 with numerical
# derivatives, stopping when g inv(H) g' < 1e-5, which for a criterion of order 1e-4 (or 1e-7
# when v = 0) leaves the bandwidth 1e-4 (or a few per cent) from the minimum. The minimum is the
# first root of the derivative above 1e-8, found here by stepping up to a change of sign and
# then bisecting. A criterion with a term that is not estimated has no minimum to find (NaN),
# and one that falls for ever (no bias, as for normal data at some orders) is minimised by the
# widest bandwidth (Inf), which the range of the data then bounds.
function minimise_mse(A::Vector{Float64}, B::Vector{Float64}, C::Vector{Float64}, p::Int, v::Int)
    a = 2p + 2 - 2v
    m = v > 0 ? 2v - 1 : 1
    Csum = sum(C)
    (isnan(Csum) || any(isnan, A) || any(isnan, B)) && return NaN
    slope(h) = a * h^(a - 1) * sum((A .+ h .* B) .^ 2) + 2 * h^a * sum((A .+ h .* B) .* B) - m * Csum / h^(m + 1)
    lo, hi = 1e-8, 1e-8
    while slope(hi) < 0
        lo = hi
        hi *= 1.05
        hi > 1e12 && return Inf
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        (mid == lo || mid == hi) && break
        slope(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end
