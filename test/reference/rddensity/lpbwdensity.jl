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
(lpdensity 3.0.1); observations with a missing `x` are dropped.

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
    grid = grid === nothing ? default_grid(data) : Float64.(collect(grid))
    isempty(grid) && fail("grid(): has length 0")
    bw = lp_bandwidths(data, grid, p, v, bwselect, kernel, cw, pw, masspoints, stdvar, regularize,
                       nlocalmin, nuniquemin)
    nh = [count(d -> abs(d - grid[j]) <= bw[j], data) for j in eachindex(grid)]
    return LPBwDensity(length(data), p, v, kernel, bwselect, [grid bw nh 1:length(grid)])
end

# lpbwdensity.ado's Mata block: the bandwidth at each grid point.
function lp_bandwidths(data, grid, p, v, bwselect, kernel, cw, pw, masspoints, stdvar, regularize,
                       nlocalmin, nuniquemin)
    args = (data, grid, p, v, kernel, cw, pw, masspoints, stdvar, regularize, nlocalmin, nuniquemin)
    bwselect === Symbol("mse-dpi") && return bw_dpi(args...; integrated = false)
    bwselect === Symbol("imse-dpi") && return fill(bw_dpi(args...; integrated = true), length(grid))
    bwselect === Symbol("mse-rot") && return bw_rot(args...; integrated = false)
    return fill(bw_rot(args...; integrated = true), length(grid))
end

# The data sorted with their weights, the distinct values and, with stdVar, all of them and the
# grid standardised; the scale comes back to undo it.
function lp_prepare(data, grid, Cw, Pw, stdVar)
    ii = sortperm(data)
    data, Cw, Pw = data[ii], Cw[ii], Pw[ii]
    dataUnique, freqUnique, _, indexUnique = mata_unique(data)
    scale = 1.0
    if stdVar
        center = sum(data) / length(data)
        scale = sqrt(stata_var(data))
        data = (data .- center) ./ scale
        dataUnique = (dataUnique .- center) ./ scale
        grid = (grid .- center) ./ scale
    end
    return data, grid, Cw, Pw, dataUnique, freqUnique, indexUnique, scale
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
function bw_rot(data, grid, p, v, kernel, Cw, Pw, massPoints, stdVar, regularize, nLocalMin,
                nUniqueMin; integrated::Bool)
    data, grid, Cw, Pw, dataUnique, _, _, scale = lp_prepare(data, grid, Cw, Pw, stdVar)
    A, B, C = rot_terms(data, grid, p, v, kernel, Cw, Pw)
    return bw_choose(A, B, C, p, v, data, dataUnique, grid, regularize, nLocalMin, nUniqueMin, integrated) .* scale
end

# The terms of the criterion of lpdensity_bwROT(): A and B, the bias of the normal reference
# model at each grid point (without the rate), and C, the variance.
function rot_terms(data, grid, p, v, kernel, Cw, Pw)
    n = length(data)
    CP = Cw .* Pw
    mean_hat = sum(data .* CP) / sum(CP)
    sd_hat = sqrt(sum(CP .* (data .- mean_hat) .^ 2) / sum(CP))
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

# The end of all four selectors: minimise the criterion at each grid point (or its sum over the
# grid when integrated), widen the bandwidth to hold at least nLocalMin observations and
# nUniqueMin distinct values, and keep it within the range of the data.
function bw_choose(A, B, C, p, v, data, dataUnique, grid, regularize, nLocalMin, nUniqueMin, integrated)
    function widen(h, g)
        regularize || return h
        nLocalMin > 0 && (h = max(h, sort(abs.(data .- g))[min(length(data), nLocalMin)]))
        nUniqueMin > 0 && (h = max(h, sort(abs.(dataUnique .- g))[min(length(dataUnique), nUniqueMin)]))
        return h
    end
    if integrated
        h = foldl(widen, grid; init = minimise_mse(A, B, C, p, v))
        return min(h, max(abs(maximum(dataUnique) - minimum(grid)), abs(minimum(dataUnique) - maximum(grid))))
    end
    return [min(widen(minimise_mse(A[j:j], B[j:j], C[j:j], p, v), grid[j]), maximum(abs.(dataUnique .- grid[j])))
            for j in eachindex(grid)]
end

# lpdensity_bwMSE() and lpdensity_bwIMSE(): the bandwidth that minimises the estimated
# (integrated) mean squared error, with preliminary rule-of-thumb bandwidths for the higher
# derivatives and for the constants of the bias and the variance.
function bw_dpi(data, grid, p, v, kernel, Cw, Pw, massPoints, stdVar, regularize, nLocalMin,
                nUniqueMin; integrated::Bool)
    data, grid, Cw, Pw, dataUnique, freqUnique, indexUnique, scale = lp_prepare(data, grid, Cw, Pw, stdVar)
    A, B, C = dpi_terms(data, grid, p, v, kernel, Cw, Pw, massPoints, dataUnique, freqUnique, indexUnique)
    return bw_choose(A, B, C, p, v, data, dataUnique, grid, regularize, nLocalMin, nUniqueMin, integrated) .* scale
end

# The terms of the criterion of lpdensity_bwMSE(): the estimated bias (A and B: the derivatives
# of order p + 1 and p + 2 times their constants) and variance (C) at each grid point.
function dpi_terms(data, grid, p, v, kernel, Cw, Pw, massPoints, dataUnique, freqUnique, indexUnique)
    n = length(data)
    ng = length(grid)
    CP = Cw .* Pw
    Fn = mata_runningsum(CP) ./ sum(CP)
    massPoints && (Fn = mata_rep(Fn[indexUnique], freqUnique))
    weights_normal = CP ./ sum(CP) .* n
    Cw = Cw ./ sum(Cw) .* n
    Pw = Pw ./ sum(Pw) .* n
    PweightsUnique = group_sums(Pw, indexUnique)

    # Preliminary bandwidths: for the density (h1), and for the derivatives p + 1 and p + 2.
    # In Mata, lpdensity_bwIROT() standardises its data and grid arguments in place, and so the
    # caller's: with nostdvar, bwMSE then works on standardised data with h1 in the original
    # units and returns a bandwidth in neither. Julia passes copies.
    irot(pp, vv) = bw_rot(data, grid, pp, vv, kernel, Cw, Pw, true, true, true, 20 + pp + 1,
                          20 + pp + 1; integrated = true)
    h1 = irot(2, 1)
    hp1 = irot(p + 2, p + 1)
    hp2 = irot(p + 3, p + 2)

    dgp_hat = zeros(ng, 2)
    const_hat = zeros(ng, 3)
    for j in 1:ng
        # The derivatives of order p + 2 and p + 1 of the distribution function.
        dgp_hat[j, 2] = derivative_fit(data, Pw, Fn, grid[j], hp2, p + 3, kernel)
        dgp_hat[j, 1] = derivative_fit(data, Pw, Fn, grid[j], hp1, p + 2, kernel)

        # The constants of the bias and the variance, within h1.
        inside = [abs(d - grid[j]) <= h1 for d in data]
        Xh = (data[inside] .- grid[j]) ./ h1
        Pw_in = Pw[inside]
        Kh = kernel_weights(Xh, h1, kernel)
        C_p_hat = [sum(Xh .^ (p + jj) .* Kh .* Pw_in) for jj in 1:p+1] ./ n
        C_p1_hat = [sum(Xh .^ (p + jj + 1) .* Kh .* Pw_in) for jj in 1:p+1] ./ n
        Xp = reduce(hcat, [Xh .^ (jj - 1) for jj in 1:p+1])
        S_hat_inv = mata_invsym(crossw(Xp, Kh .* Pw_in, Xp) ./ n)
        if v == 0
            G_hat = crossw(Xp, Kh .^ 2 .* Pw_in, Xp) ./ n
        else
            if massPoints
                Y, XhG = Fn[indexUnique], (dataUnique .- grid[j]) ./ h1
                inG, PwG, freq = inside[indexUnique], PweightsUnique, freqUnique
            else
                Y, XhG, inG, PwG, freq = Fn, (data .- grid[j]) ./ h1, inside, Pw, nothing
            end
            KhG = kernel_weights(XhG, h1, kernel) .* inG
            XpKP = reduce(hcat, [XhG .^ (jj - 1) .* KhG .* PwG for jj in 1:p+1])
            G = influence(XpKP, Y, n, freq, weights_normal)
            G_hat = (G' * G) ./ n
        end
        const_hat[j, 1] = factorial(v) * (S_hat_inv*C_p_hat)[v+1]
        const_hat[j, 2] = factorial(v) * (S_hat_inv*C_p1_hat)[v+1]
        V = abs((S_hat_inv*G_hat*S_hat_inv)[v+1, v+1])
        if v > 0
            const_hat[j, 3] = factorial(v) * sqrt(V / (n * h1))
        else
            share = min(max(count(<=(grid[j]), data) / n, 1 / n), 1 - 1 / n)
            const_hat[j, 3] = factorial(v) * sqrt(V / (0.5 * n^2) * h1 * share * (1 - share))
        end
    end
    return dgp_hat[:, 1] .* const_hat[:, 1], dgp_hat[:, 2] .* const_hat[:, 2], const_hat[:, 3] .^ 2
end

# lpdensity_bwMSE: the coefficient of the highest power in a local fit of the distribution
# function with k + 1 terms within h, scaled to the derivative of order k - 1 (over its
# factorial).
function derivative_fit(data, Pw, Fn, g, h, k, kernel)
    inside = [abs(d - g) <= h for d in data]
    Xh = (data[inside] .- g) ./ h
    Kh = Pw[inside] .* kernel_weights(Xh, h, kernel)
    Xp = reduce(hcat, [Xh .^ (jj - 1) for jj in 1:k+1])
    return (mata_invsym(crossw(Xp, Kh, Xp))*crossw(Xp, Kh, Fn[inside]))[k] / h^(k - 1)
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
# then bisecting.
function minimise_mse(A::Vector{Float64}, B::Vector{Float64}, C::Vector{Float64}, p::Int, v::Int)
    a = 2p + 2 - 2v
    m = v > 0 ? 2v - 1 : 1
    Csum = sum(C)
    slope(h) = a * h^(a - 1) * sum((A .+ h .* B) .^ 2) + 2 * h^a * sum((A .+ h .* B) .* B) - m * Csum / h^(m + 1)
    lo, hi = 1e-8, 1e-8
    while slope(hi) < 0
        lo = hi
        hi *= 1.05
        hi > 1e12 && return NaN
    end
    for _ in 1:200
        mid = (lo + hi) / 2
        (mid == lo || mid == hi) && break
        slope(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end
