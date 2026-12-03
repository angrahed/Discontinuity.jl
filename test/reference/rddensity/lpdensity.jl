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
(lpdensity 3.0.1); observations with a missing `x` are dropped.

Keywords, as Stata's options:

- `grid`: the evaluation points (by default the 19 quantiles at 5, 10, ..., 95 per cent);
- `bw`: the bandwidth, a number or one per grid point; by default chosen by
  [`lpbwdensity`](@ref) with `bwselect = :mse_dpi` (`:imse_dpi`, `:mse_rot`, `:imse_rot`);
- `p = 2` (0 to 7), the order of the fit; `q = p + 1`, the order for the robust confidence
  interval (`q = p` gives the conventional one); `v = 1`, the derivative of the distribution
  function estimated (0 the distribution function, 1 the density);
- `kernel = :triangular` (`:epanechnikov`, `:uniform`); `scale = 1`, a factor applied to the
  estimates and standard errors; `level = 95`;
- `ciuniform = false`: a uniform confidence band over the grid, whose critical value is
  simulated from `cisimul = 2000` draws of `rng` (Stata draws its own, so this value differs);
- `masspoints = true`: adjust for repeated values; `regularize`, `nlocalmin`, `nuniquemin` and
  `stdvar` are passed to the bandwidth selector;
- `cweights`, `pweights`: weights of the distribution function and of the fit (columns of
  `table`, or vectors with the vector method).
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
    scale < 0 && fail("scale(): incorrectly specified: should be between 0 and 1")
    (level <= 0 || level >= 100) && fail("level(): incorrectly specified: should be between 0 and 100")
    cisimul <= 0 && fail("cisimul(): incorrectly specified: should be strictly positive")
    nlocalmin = nlocalmin < 0 ? 20 + p + 1 : Int(nlocalmin)
    nuniquemin = nuniquemin < 0 ? 20 + p + 1 : Int(nuniquemin)
    grid = grid === nothing ? default_grid(data) : Float64.(collect(grid))
    isempty(grid) && fail("grid(): has length 0")

    if bw === nothing
        bws = lp_bandwidths(data, grid, p, v, bwselect, kernel, cw, pw, masspoints, stdvar,
                            regularize, nlocalmin, nuniquemin)
    else
        bws = bw isa Real ? fill(Float64(bw), length(grid)) : Float64.(collect(bw))
        length(bws) == length(grid) || fail("bw(): has different length as grid()")
        bwselect = Symbol("user provided")
    end
    result = lpdensity_fn(data, grid, bws, p, q, v, kernel, cw, pw, masspoints, Float64(scale),
                          1 - level / 100, ciuniform, Int(cisimul), rng)
    return LPDensity(length(data), p, q, v, kernel, bwselect, Float64(scale), Float64(level),
                     ciuniform, result)
end

# The data and the two weights, without the observations whose x is missing; lpdensity.ado
# requires the weights to be present wherever x is.
function lp_sample(x::AbstractVector, cweights, pweights)
    keep = present!(fill(true, length(x)), x)
    data = floats(x, keep)
    isempty(data) && fail("x has length 0")
    function weights(w, name)
        w === nothing && return ones(length(data))
        length(w) == length(x) || fail("$name(): has different length as x")
        all(present, view(w, keep)) || fail("$name(): has different length as x")
        return floats(w, keep)
    end
    return data, weights(cweights, "cweights"), weights(pweights, "pweights")
end

# `pctile ..., nq(20)`: the quantiles at 5, 10, ..., 95 per cent.
default_grid(data::Vector{Float64}) = (s = sort(data); [stata_pctile(s, 5k) for k in 1:19])

# lpdensity_fn(): the estimates at each grid point. Each fit regresses the (weighted) empirical
# distribution function on powers of (x - grid) / bw, and its influence function gives the
# standard errors and, for a uniform band, their correlation across the grid.
function lpdensity_fn(data::Vector{Float64}, grid::Vector{Float64}, bw::Vector{Float64}, p::Int,
                      q::Int, v::Int, kernel::Symbol, Cweights::Vector{Float64},
                      Pweights::Vector{Float64}, massPoints::Bool, scale::Float64, size::Float64,
                      ciuniform::Bool, cisimul::Int, rng::AbstractRNG)
    ii = sortperm(data)
    data = data[ii]
    Cweights = Cweights[ii]
    Pweights = Pweights[ii]
    n = length(data)
    ng = length(grid)
    dataUnique, freqUnique, _, indexUnique = mata_unique(data)

    CP = Cweights .* Pweights
    Fn = mata_runningsum(CP) ./ sum(CP)
    massPoints && (Fn = mata_rep(Fn[indexUnique], freqUnique))
    weights_normal = CP ./ sum(CP) .* n
    Pweights = Pweights ./ sum(Pweights) .* n
    PweightsUnique = group_sums(Pweights, indexUnique)

    Result = fill(NaN, ng, 10)
    iff_p = zeros(n, ng)
    iff_q = zeros(n, ng)          # missing in Mata, whose cross() skips them: se_q is 0 if q == p
    for j in 1:ng
        Result[j, 10] = j
        Result[j, 1] = grid[j]
        Result[j, 2] = bw[j]
        index_temp = [abs(d - grid[j]) <= bw[j] for d in data]
        Result[j, 3] = count(index_temp)

        if massPoints
            Y, Xh = Fn[indexUnique], (data[indexUnique] .- grid[j]) ./ bw[j]
            inside, Pw, freq = index_temp[indexUnique], PweightsUnique, freqUnique
        else
            Y, Xh = Fn, (data .- grid[j]) ./ bw[j]
            inside, Pw, freq = index_temp, Pweights, nothing
        end
        Kh = kernel_weights(Xh, bw[j], kernel) .* inside
        Result[j, 4], iff_p[:, j] = lp_fit(Y, Xh, Kh, Pw, p, v, n, bw[j], freq, weights_normal)
        if q > p
            Result[j, 5], iff_q[:, j] = lp_fit(Y, Xh, Kh, Pw, q, v, n, bw[j], freq, weights_normal)
        end
    end

    CovMat_p = (iff_p' * iff_p) ./ n
    CovMat_q = (iff_q' * iff_q) ./ n
    Result[:, 6] = sqrt.(abs.(diag(CovMat_p)))
    Result[:, 7] = sqrt.(abs.(diag(CovMat_q)))
    Result[:, 4:7] .*= scale

    if !ciuniform
        critVal = norminvcdf(1 - size / 2)
    else
        # The (1 - size) quantile of the largest |t| over the grid, by simulation.
        Cov, se = q > p ? (CovMat_q, Result[:, 7]) : (CovMat_p, Result[:, 6])
        Corr = (Cov .* scale^2) ./ (se * se')
        F = cholesky(Symmetric(Corr, :L); check = false)
        critVal = issuccess(F) ?
            mata_quantile(sort(vec(maximum(abs.(F.L * randn(rng, ng, cisimul)); dims = 1))), 1 - size) : NaN
    end
    est, se = q > p ? (5, 7) : (4, 6)
    Result[:, 8] = Result[:, est] .- critVal .* Result[:, se]
    Result[:, 9] = Result[:, est] .+ critVal .* Result[:, se]
    return Result
end

# The sum of v over each run of equal values, from the running sum at the last index of each
# run, as lpdensity_fn forms PweightsUnique.
function group_sums(v::Vector{Float64}, last::Vector{Int})
    s = mata_runningsum(v)[last]
    return length(s) > 1 ? s .- [0.0; s[1:end-1]] : s
end

# K((x - grid) / h) / h with the kernel constants, as lpdensity_fn writes it.
function kernel_weights(Xh::Vector{Float64}, h::Float64, kernel::Symbol)
    kernel === :triangular && return (1 .- abs.(Xh)) ./ h
    kernel === :uniform && return fill(0.5 / h, length(Xh))
    return 0.75 .* (1 .- Xh .^ 2) ./ h
end

# lpdensity_fn, one fit of order k at one grid point: the estimate of the v-th derivative and
# each observation's influence on it. With mass points the rows are the distinct values and
# `freq` spreads the influence back over the observations.
function lp_fit(Y::Vector{Float64}, Xh::Vector{Float64}, Kh::Vector{Float64}, Pw::Vector{Float64},
                k::Int, v::Int, n::Int, h::Float64, freq, weights_normal::Vector{Float64})
    Xp = reduce(hcat, [Xh .^ (jj - 1) for jj in 1:k+1])
    XpKP = Xp .* (Kh .* Pw)
    XhKhXh_inv = mata_invsym((Xp' * XpKP) ./ n)
    est = factorial(v) * (XhKhXh_inv * (XpKP' * Y))[v+1] / h^v / n
    G = influence(XpKP, Y, n, freq, weights_normal)
    iff = vec((XhKhXh_inv * G')[v+1, :]) .* factorial(v) ./ sqrt(n * h^(2v))
    return est, iff
end

# lpdensity_fn's G: each observation's influence on the cross-products of the fit, from their
# sums over the rows at and above it, less their mean, times the normalised weight.
function influence(XpKP::Matrix{Float64}, Y::Vector{Float64}, n::Int, freq, weights_normal::Vector{Float64})
    m, K = size(XpKP)
    F = (XpKP' * Y) ./ n
    G = Matrix{Float64}(undef, n, K)
    for jj in 1:K
        tail = reverse(mata_runningsum(XpKP[m:-1:1, jj]) ./ n)
        freq === nothing || (tail = mata_rep(tail, freq))
        G[:, jj] = (tail .- F[jj]) .* weights_normal
    end
    return G
end
