# rdplot: binned means and a global polynomial fit on each side of the cutoff, with the
# data-driven numbers of bins of Calonico, Cattaneo and Titiunik (2015), the numbers of Stata's
# rdplot 11.1.1.

"""
    RDPlot

The result of [`rdplot`](@ref). Stata's `e()`: `N`, `N_l`, `N_r`, `N_h_l`, `N_h_r`, `c`,
`p`, `J_star_l`, `J_star_r`, `coef_l`, `coef_r`, `coef_covs`. `bins` is a table with a row
for each bin that holds data, the columns of Stata's `genvars` (`id`, `N`, `min_bin`,
`max_bin`, `mean_bin`, `mean_x`, `mean_y`, `se_y`, `ci_l`, `ci_r`); `curve` holds the
fitted polynomial on 500 points a side (`x`, `y`, `side`). `id` and `hat_y` give each row of
the input its bin and fitted value (`missing` for rows not used). `plot(m)` draws it.
"""
struct RDPlot
    depvar::String
    runningvar::String
    covs::Vector{String}
    c::Float64
    p::Int
    kernel::String
    binselect::String
    N::Int
    N_l::Int
    N_r::Int
    N_h_l::Int
    N_h_r::Int
    h_l::Float64
    h_r::Float64
    J_star_l::Int
    J_star_r::Int
    J_IMSE::NTuple{2,Int}
    J_MV::NTuple{2,Int}
    manual::Bool
    scale_l::Float64
    scale_r::Float64
    bin_avg_l::Float64
    bin_avg_r::Float64
    bin_med_l::Float64
    bin_med_r::Float64
    coef_l::Vector{Float64}
    coef_r::Vector{Float64}
    coef_covs::Vector{Float64}
    masspoints_found::Bool
    ci::Float64
    shade::Bool
    x_min::Float64
    x_max::Float64
    bins::NamedTuple{(:id, :N, :min_bin, :max_bin, :mean_bin, :mean_x, :mean_y, :se_y, :ci_l, :ci_r),
                     Tuple{Vector{Int},Vector{Int},Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64},
                           Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64}}}
    curve::NamedTuple{(:x, :y, :side),Tuple{Vector{Float64},Vector{Float64},Vector{Symbol}}}
    id::Vector{Union{Missing,Int}}
    hat_y::Vector{Union{Missing,Float64}}
end

"""
    rdplot(table, y, x; c = 0, kwargs...)
    rdplot(y::AbstractVector, x::AbstractVector; c = 0, kwargs...)

An RD plot: means of `y` in bins of `x` on each side of the cutoff `c`, and a global
polynomial of order `p` (default 4) fitted on each side. A port of Stata's `rdplot` 11.1.1.

- `binselect`: how the number of bins is chosen: `:es`, `:esmv` (the default), `:espr`,
  `:esmvpr` for evenly spaced bins, `:qs`, `:qsmv`, `:qspr`, `:qsmvpr` for quantile-spaced
  ones; `mv` mimics the variance, `pr` uses polynomial regression instead of spacings.
  `nbins` sets the numbers by hand (one number, or `(left, right)`), `scale` multiplies them.
- `h` (one number or `(left, right)`, the whole range by default) and `kernel` (`:uniform`
  by default) weight the polynomial fit; `weights` adds weights to it.
- `covs` adjusts for covariates; `covs_eval = :mean` (the default) evaluates them at their
  means, anything else at zero. `covs_drop` as in [`rdrobust`](@ref).
- `support = (lo, hi)` widens the range the bins cover; `masspoints` as in `rdrobust`.
- `ci`: the level of the intervals around each bin's mean (none by default); `shade` draws
  them as a band.
"""
function rdplot(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                covs = nothing, weights = nothing, kwargs...)
    yv, xv, _, Z, _, wv, names = tablecolumns(table, y, x, nothing, covs, nothing, weights)
    return rdplot_fit(yv, xv, Z, wv, names; kwargs...)
end

function rdplot(y::AbstractVector, x::AbstractVector; covs = nothing, weights = nothing, covnames = nothing, kwargs...)
    Z = covariatecolumns(covs)
    zn = Z === nothing ? String[] : covnames === nothing ? ["z$j" for j in eachindex(Z)] : String.(covnames)
    names = (yname = "y", xname = "x", tname = "", znames = zn, clname = "",
             wname = weights === nothing ? "" : "weights")
    return rdplot_fit(y, x, Z, weights, names; kwargs...)
end

const BINSELECTS = (:es, :esmv, :espr, :esmvpr, :qs, :qsmv, :qspr, :qsmvpr)

# Mata's rangen(a, b, n): n points from a to b in n - 1 equal steps, the last exactly b.
function rangen(a::Float64, b::Float64, n::Int)
    n == 1 && return [a]
    step = (b - a) / (n - 1)
    out = [a + (i - 1) * step for i in 1:n]
    out[n] = b
    return out
end

# Stata's rdplot keeps two things in float variables, which Stata makes by default: the edges
# of quantile-spaced bins (`pctile`), so an observation lying on an edge can fall in the bin
# below, and the fitted values that adjust for covariates (`predict`), which carry an error of
# about 1e-7 into the bins' standard errors. The port keeps both in double precision; the
# tests set this to reproduce Stata's numbers.
const STATA_FLOATS = Ref(false)
stata_float(v::Float64) = STATA_FLOATS[] ? Float64(Float32(v)) : v

# Stata chooses the numbers of bins from polynomials in powers of x itself. When x lies far from
# zero relative to its spread (years, dates, a score with a cutoff of 1,000) the moment matrix
# of those powers is close to singular: Stata's bin counts then change with the level of x, and
# they are rounding noise. The port fits the same polynomials in powers of (x - c) / range, where
# they do not depend on the level of x; this switch fits them in powers of x, as Stata does.
const STATA_RAW_POWERS = Ref(false)

# rdrobust_groupid(): for each x (sorted), the last j with at[j] <= x, or 0 if none.
function groupid(x::AbstractVector{Float64}, at::Vector{Float64})
    out = zeros(Int, length(x))
    j = length(at)
    for i in length(x):-1:1
        while j > 0 && !(at[j] <= x[i])
            j -= 1
        end
        out[i] = j
    end
    return out
end

# The distinct values of sorted data.
ndistinct_sorted(x::AbstractVector{Float64}) = isempty(x) ? 0 : 1 + count(i -> x[i] != x[i-1], 2:length(x))

# rdrobust_kweight with the bandwidth h: K((x - c) / h) / h, positive within one bandwidth.
@inline function plotweight(kernel::Symbol, x::Float64, c::Float64, h::Float64)
    u = (x - c) / h
    a = abs(u)
    a <= 1 || return 0.0
    kernel === :epanechnikov && return 0.75 * (1 - u^2) / h
    kernel === :uniform && return 0.5 / h
    return (1 - a) / h
end

function rdplot_fit(y, x, Z, weights, names; c::Real = 0, p::Integer = 4, nbins = nothing, binselect = :esmv,
                    scale = nothing, kernel = :uniform, h = nothing, support = nothing, masspoints = :adjust,
                    covs_eval = :mean, covs_drop = :pinv, ci::Real = 0, shade::Bool = false, checks::Bool = true)
    c = Float64(c); p = Int(p)
    kernel = kernelname(kernel)
    masspoints = masspointsname(masspoints)
    covs_drop = covsdropname(covs_drop)
    bsel = Symbol(lowercase(String(binselect)))
    bsel in BINSELECTS || fail("binselect = :$binselect is not one of $(join(BINSELECTS, ", "))")
    nb = nbins === nothing ? (0, 0) : nbins isa Real ? (Int(nbins), Int(nbins)) : (Int(nbins[1]), Int(nbins[2]))
    sc = scale === nothing ? (1.0, 1.0) : scale isa Real ? (Float64(scale), Float64(scale)) : (Float64(scale[1]), Float64(scale[2]))
    p > 1 && Z !== nothing &&
        @info "covs is meant for plotting rdrobust estimates (local linear). With p > 1, results may not be visually compatible with the binned means depicted due to the underlying assumptions used."

    # The rows sorted by x: the left side, x < c, is the first n_l.
    inp = rdinput(y, x, nothing, Z, nothing, weights, names; covs_drop, sortx = true, nn = false)
    X = inp.x; Y = inp.y
    N = length(X)
    N == 0 && fail("no rows without a missing value")
    x_min, x_max = X[1], X[N]
    if support !== nothing
        length(support) == 2 || fail("support takes two numbers, (lo, hi)")
        support[1] < x_min && (x_min = Float64(support[1]))
        support[2] > x_max && (x_max = Float64(support[2]))
    end
    range_l = abs(c - x_min); range_r = abs(x_max - c)
    n_l = searchsortedfirst(X, c; lt = <) - 1
    n_r = N - n_l; n = N
    L = 1:n_l; R = n_l+1:N
    x_l = view(X, L); x_r = view(X, R); y_l = view(Y, L); y_r = view(Y, R)
    sd_l = sqrt(stata_var(y_l)); sd_r = sqrt(stata_var(y_r))
    hs = h === nothing ? (range_l, range_r) : sides(h, "h")
    n_h_l = n_l - (searchsortedfirst(X, c - hs[1]; lt = <) - 1)
    n_h_r = searchsortedlast(X, c + hs[2]; lt = <) - n_l
    if checks
        (c <= x_min || c >= x_max) && fail("c should be set within the range of $(inp.xname)")
        (p < 0 || nb[1] < 0 || nb[2] < 0) && fail("p and nbins should be positive integers")
        n < 20 && fail("Not enough observations to perform bin calculations")
    end

    found = false
    if masspoints in (:check, :adjust)
        M_l = ndistinct_sorted(x_l); M_r = ndistinct_sorted(x_r)
        if 1 - M_l / n_l >= 0.2 || 1 - M_r / n_r >= 0.2
            found = true
            @warn "Mass points detected in the running variable." * (masspoints === :check ? " Try using masspoints = :adjust." : "")
            if masspoints === :adjust
                bsel = bsel === :es ? :espr : bsel === :esmv ? :esmvpr : bsel === :qs ? :qspr : bsel === :qsmv ? :qsmvpr : bsel
            end
        end
    end

    # The polynomial fit of order p (rdplot.ado, lines 318 to 395), in powers of (x - c) / s,
    # with s the side's bandwidth, from moments summed in one pass; the coefficients are then
    # scaled back to powers of x - c.
    dZ = size(inp.z, 2)
    fit_l = plotfit(inp, L, c, hs[1], p, kernel)
    fit_r = plotfit(inp, R, c, hs[2], p, kernel)
    (fit_l === nothing || fit_r === nothing) && fail("The polynomial of order $p cannot be fitted on one side of the cutoff.")
    gamma_p = Float64[]
    gammaZ = 0.0
    if dZ == 0
        coef_l = fit_l.invG * fit_l.U[:, 1]; coef_r = fit_r.invG * fit_r.U[:, 1]
    else
        colsZ = 2:1+dZ
        UiGU_l = fit_l.U[:, colsZ]' * (fit_l.invG * fit_l.U); UiGU_r = fit_r.U[:, colsZ]' * (fit_r.invG * fit_r.U)
        ZWZ = (fit_r.ZWD[:, colsZ] - UiGU_r[:, colsZ]) + (fit_l.ZWD[:, colsZ] - UiGU_l[:, colsZ])
        ZWY = (fit_r.ZWD[:, 1:1] - UiGU_r[:, 1:1]) + (fit_l.ZWD[:, 1:1] - UiGU_l[:, 1:1])
        coll = covs_drop === :invsym ? 1 : covs_drop === :pinv ? 2 : 0
        gamma_p = vec(covariate_coefficients(ZWZ, ZWY, coll))
        s_Y = vcat(1.0, -gamma_p)
        coef_l = fit_l.invG * fit_l.U * s_Y; coef_r = fit_r.invG * fit_r.U * s_Y
        Symbol(covs_eval) === :mean && (gammaZ = dot(vec(sum(inp.z; dims = 1)) ./ N, gamma_p))
    end
    coef_l = coef_l ./ fit_l.s .^ (0:p); coef_r = coef_r ./ fit_r.s .^ (0:p)
    nplot = 500
    powers(v, k) = reduce(hcat, [(v .- c) .^ j for j in 0:k]; init = zeros(length(v), 0))
    xp_l = rangen(c - hs[1], c, nplot); xp_r = rangen(c, c + hs[2], nplot)
    yp_l = powers(xp_l, p) * coef_l .+ gammaZ
    yp_r = powers(xp_r, p) * coef_r .+ gammaZ

    # The numbers of bins (rdplot.ado, lines 401 to 588).
    J = binnumbers(x_l, x_r, y_l, y_r, c, x_min, x_max, n; raw = STATA_RAW_POWERS[])
    picks = Dict(:es => (J.es_hat_dw, J.es_hat_mv, J.es_hat_dw), :esmv => (J.es_hat_mv, J.es_hat_mv, J.es_hat_dw),
                 :espr => (J.es_chk_dw, J.es_chk_mv, J.es_chk_dw), :esmvpr => (J.es_chk_mv, J.es_chk_mv, J.es_chk_dw),
                 :qs => (J.qs_hat_dw, J.qs_hat_mv, J.qs_hat_dw), :qsmv => (J.qs_hat_mv, J.qs_hat_mv, J.qs_hat_dw),
                 :qspr => (J.qs_chk_dw, J.qs_chk_mv, J.qs_chk_dw), :qsmvpr => (J.qs_chk_mv, J.qs_chk_mv, J.qs_chk_dw))
    Jorig, Jmv, Jimse = picks[bsel]
    J_l, J_r = Jorig
    manual = nb[1] != 0 && nb[2] != 0
    manual && ((J_l, J_r) = nb)
    if sd_l == 0
        J_l = 1
        @warn "Not enough variability in the outcome variable below the threshold."
    end
    if sd_r == 0
        J_r = 1
        @warn "Not enough variability in the outcome variable above the threshold."
    end
    (isfinite(sc[1]) && isfinite(sc[2])) || fail("scale should be a finite number, or two")
    J_star_l = Int(round(sc[1] * J_l, RoundNearestTiesAway))
    J_star_r = Int(round(sc[2] * J_r, RoundNearestTiesAway))
    (J_star_l < 1 || J_star_r < 1) &&
        fail("scale leaves no bin on one side of the cutoff: the numbers of bins before scaling are $J_l and $J_r")

    # The bins' edges and each row's bin (rdplot.ado, lines 617 to 641).
    if bsel in (:es, :espr, :esmv, :esmvpr)
        binsL = rangen(x_min - 1e-8, c, J_star_l + 1)
        binsR = rangen(c, x_max + 1e-8, J_star_r + 1)
    else
        binsL = vcat(x_min - 1e-8, [stata_float(stata_pctile(x_l, 100 * i / J_star_l)) for i in 1:J_star_l-1], c)
        binsR = vcat(c, [stata_float(stata_pctile(x_r, 100 * i / J_star_r)) for i in 1:J_star_r-1], x_max + 1e-8)
    end
    bin_l = groupid(x_l, binsL); bin_r = groupid(x_r, binsR)
    (any(==(0), bin_l) || any(==(0), bin_r)) && fail("a row falls outside the bins")
    ids = vcat(bin_l .- (J_star_l + 1), bin_r)

    # Covariates at their means: the outcome's fitted values from a regression on the
    # covariates and a dummy for each bin (rdplot.ado, lines 648 to 667).
    yb_l = y_l; yb_r = y_r
    if dZ > 0 && Symbol(covs_eval) === :mean
        yhat = stata_float.(binfitted(Y, inp.z, ids))
        yb_l = view(yhat, L); yb_r = view(yhat, R)
    end

    tl = collapse(x_l, yb_l, bin_l); tr = collapse(x_r, yb_r, bin_r)
    min_l = binsL[1:J_star_l]; max_l = binsL[2:J_star_l+1]
    min_r = binsR[1:J_star_r]; max_r = binsR[2:J_star_r+1]
    len_l = max_l .- min_l; len_r = max_r .- min_r
    bid = vcat(tl.id .- J_star_l .- 1, tr.id)
    bN = vcat(tl.N, tr.N)
    bmin = vcat(min_l[tl.id], min_r[tr.id]); bmax = vcat(max_l[tl.id], max_r[tr.id])
    bmid = vcat((min_l .+ max_l)[tl.id] ./ 2, (min_r .+ max_r)[tr.id] ./ 2)
    se = vcat(sqrt.(tl.var) ./ sqrt.(tl.N), sqrt.(tr.var) ./ sqrt.(tr.N))
    my = vcat(tl.mean_y, tr.mean_y)
    quant = [-tdistinvcdf(max(k - 1, 1), abs((1 - ci / 100) / 2)) for k in bN]
    bins = (id = bid, N = bN, min_bin = bmin, max_bin = bmax, mean_bin = bmid, mean_x = vcat(tl.mean_x, tr.mean_x),
            mean_y = my, se_y = se, ci_l = my .- quant .* se, ci_r = my .+ quant .* se)
    curve = (x = vcat(xp_l, xp_r), y = vcat(yp_l, yp_r), side = vcat(fill(:left, nplot), fill(:right, nplot)))

    # Each input row's bin and fitted value, as genvars gives them. Every row's bin holds data.
    nrow = length(x)
    rowid = Vector{Union{Missing,Int}}(missing, nrow)
    hat = Vector{Union{Missing,Float64}}(missing, nrow)
    for (k, r) in enumerate(inp.rows)
        id = ids[k]
        rowid[r] = id
        coef = id < 0 ? coef_l : coef_r
        hat[r] = sum(((X[k] - c)^j) * coef[j+1] for j in 0:p)
    end

    return RDPlot(inp.yname, inp.xname, inp.znames, c, p, kernellabel(kernel), String(bsel), N, n_l, n_r, n_h_l, n_h_r,
                  hs[1], hs[2], J_star_l, J_star_r, Jimse, Jmv, manual, J_star_l / Jimse[1], J_star_r / Jimse[2],
                  sum(len_l) / J_star_l, sum(len_r) / J_star_r, stata_median(len_l), stata_median(len_r),
                  coef_l, coef_r, gamma_p, found, Float64(ci), shade, x_min, x_max, bins, curve, rowid, hat)
end

# One side's weighted polynomial fit in r = (x - c) / s, s its bandwidth: the inverse Gram
# matrix (Mata's cholinv, `nothing` where it fails), U = sum w r^j (y, z) and, with
# covariates, ZWD = sum w z (y, z)'. Rows outside the bandwidth have no weight and are skipped.
function plotfit(inp::RDInput, rows::UnitRange{Int}, c::Float64, h::Float64, p::Int, kernel::Symbol)
    X, Y, Zm = inp.x, inp.y, inp.z
    dZ = size(Zm, 2)
    s = h
    M = zeros(2p + 1)
    U = zeros(p + 1, 1 + dZ)
    ZWD = zeros(dZ, 1 + dZ)
    hw = h + 1e-8
    weighted = !isempty(inp.w)
    rk = zeros(2p + 1)
    @inbounds for i in rows
        w = plotweight(kernel, X[i], c, hw)
        weighted && (w *= inp.w[i])
        w == 0 && continue
        r = (X[i] - c) / s
        rk[1] = w
        for m in 2:2p+1
            rk[m] = rk[m-1] * r
        end
        for m in 1:2p+1
            M[m] += rk[m]
        end
        for j in 1:p+1
            U[j, 1] += rk[j] * Y[i]
            for t in 1:dZ
                U[j, 1+t] += rk[j] * Zm[i, t]
            end
        end
        for t in 1:dZ
            wz = w * Zm[i, t]
            ZWD[t, 1] += wz * Y[i]
            for u in 1:dZ
                ZWD[t, 1+u] += wz * Zm[i, u]
            end
        end
    end
    invG = cholinv([M[a+b-1] for a in 1:p+1, b in 1:p+1])
    invG === nothing && return nothing
    return (; invG, U, ZWD, s)
end

stata_median(v::Vector{Float64}) = (s = sort(v); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

# The IMSE-optimal and variance-mimicking numbers of bins of each kind (rdplot.ado, lines 401
# to 529), from global polynomials of order 4 (or 3, or 2) on each side, the order dropped while
# either side's Gram matrix fails Mata's cholinv. Everything comes from the moments sum t^m,
# sum t^j y and sum t^j y^2 of one pass and one more pass over neighbouring rows.
#
# The polynomials are in t = (x - c) / s, with s the side's range, so that the fit and the bin
# counts do not depend on the level or the units of x, and the order drops only when a side has
# too few distinct values. Stata's are in powers of x itself (`raw`: t = x): the same polynomial
# in exact arithmetic, and the same numbers of bins wherever x is near zero, but with x far
# from zero its Gram matrix fails cholinv, or passes it with few digits left.
function binnumbers(x_l, x_r, y_l, y_r, c, x_min, x_max, n; raw::Bool = false)
    span(xs, i) = isempty(xs) || xs[i] == c ? 1.0 : abs(xs[i] - c)
    origin = raw ? 0.0 : Float64(c)
    s_l = raw ? 1.0 : span(x_l, firstindex(x_l))
    s_r = raw ? 1.0 : span(x_r, lastindex(x_r))
    moments(xs, ys, s) = begin
        S = zeros(9); Sy = zeros(5); Sy2 = zeros(5)
        @inbounds for i in eachindex(xs)
            x = (xs[i] - origin) / s; y = ys[i]; t = 1.0
            for m in 1:9
                S[m] += t
                m <= 5 && (Sy[m] += t * y; Sy2[m] += t * y * y)
                t *= x
            end
        end
        (S, Sy, Sy2)
    end
    ML = moments(x_l, y_l, s_l); MR = moments(x_r, y_r, s_r)
    gram(S, k) = [S[a+b-1] for a in 1:k+1, b in 1:k+1]
    k = 4
    while true
        ok = cholinv(gram(ML[1], k)) !== nothing && cholinv(gram(MR[1], k)) !== nothing
        ok && break
        k == 2 && fail("The polynomial that chooses the number of bins cannot be fitted.")
        k -= 1
    end
    function side(xs, ys, (S, Sy, Sy2), s)
        invG = cholinv(gram(S, k))
        g1 = invG * Sy[1:k+1]; g2 = invG * Sy2[1:k+1]
        m = length(xs)
        v = stata_var(ys)
        mu1sq = s2 = dxdy2 = dxs2b = dx2mu1b = dy2 = 0.0
        @inbounds for i in 1:m
            x = xs[i]; t = (x - origin) / s
            mu1sq += (dpoly(g1, t, k) / s)^2
            e = poly(g2, t, k) - poly(g1, t, k)^2
            s2 += e < 0 ? v : e
            i == m && continue
            dx = xs[i+1] - x; dy = ys[i+1] - ys[i]; tbar = ((xs[i+1] + x) / 2 - origin) / s
            dxdy2 += dx * dy^2
            dy2 += dy^2
            sb = poly(g2, tbar, k) - poly(g1, tbar, k)^2
            dxs2b += dx * (sb < 0 ? v : sb)
            dx2mu1b += dx^2 * (dpoly(g1, tbar, k) / s)^2
        end
        return (; m, mu1sq, s2, dxdy2, dxs2b, dx2mu1b, dy2, v)
    end
    L = side(x_l, y_l, ML, s_l); R = side(x_r, y_r, MR, s_r)
    B_es = ((c - x_min)^2 / (12n) * L.mu1sq, (x_max - c)^2 / (12n) * R.mu1sq)
    V_es_hat = ((0.5 / (c - x_min)) * L.dxdy2, (0.5 / (x_max - c)) * R.dxdy2)
    V_es_chk = ((1 / (c - x_min)) * L.dxs2b, (1 / (x_max - c)) * R.dxs2b)
    B_qs = (L.m^2 / (24n) * L.dx2mu1b, R.m^2 / (24n) * R.dx2mu1b)
    V_qs_hat = ((1 / (2L.m)) * L.dy2, (1 / (2R.m)) * R.dy2)
    V_qs_chk = ((1 / L.m) * L.s2, (1 / R.m) * R.s2)
    imse(B, V) = (ceilint((2B[1] / V[1] * n)^(1 / 3)), ceilint((2B[2] / V[2] * n)^(1 / 3)))
    mv(V) = (ceilint((L.v / V[1]) * (n / log(n)^2)), ceilint((R.v / V[2]) * (n / log(n)^2)))
    return (es_hat_dw = imse(B_es, V_es_hat), es_chk_dw = imse(B_es, V_es_chk),
            qs_hat_dw = imse(B_qs, V_qs_hat), qs_chk_dw = imse(B_qs, V_qs_chk),
            es_hat_mv = mv(V_es_hat), es_chk_mv = mv(V_es_chk), qs_hat_mv = mv(V_qs_hat), qs_chk_mv = mv(V_qs_chk))
end

# The polynomial sum g[j+1] x^j of order k at x, and its derivative.
function poly(g::Vector{Float64}, x::Float64, k::Int)
    acc = 0.0; t = 1.0
    for j in 1:k+1
        acc += t * g[j]; t *= x
    end
    return acc
end
function dpoly(g::Vector{Float64}, x::Float64, k::Int)
    acc = 0.0; t = 1.0
    for j in 1:k
        acc += j * t * g[j+1]; t *= x
    end
    return acc
end

ceilint(v::Float64) = isfinite(v) ? Int(ceil(v)) : fail("the number of bins is not defined (no variability in the data)")

# rdrobust_collapse(): for each bin that holds rows (the rows sorted by bin), its count and the
# means of x and y and the variance of y.
function collapse(xs, ys, bin)
    id = Int[]; N = Int[]; mx = Float64[]; my = Float64[]; vy = Float64[]
    i = 1
    while i <= length(bin)
        j = i
        while j < length(bin) && bin[j+1] == bin[i]
            j += 1
        end
        k = j - i + 1
        push!(id, bin[i]); push!(N, k)
        push!(mx, sum(@view xs[i:j]) / k)
        push!(my, sum(@view ys[i:j]) / k)
        push!(vy, k > 1 ? stata_var(view(ys, i:j)) : NaN)
        i = j + 1
    end
    return (; id, N, mean_x = mx, mean_y = my, var = vy)
end

# `regress y covs i.bin` then `predict`: the fitted values of a regression on the covariates
# and a dummy for each bin, which is the bin's mean plus the covariates' within-bin deviation.
# The rows are sorted by bin.
function binfitted(y::Vector{Float64}, Z::Matrix{Float64}, bin::Vector{Int})
    n = length(y)
    yd = copy(y); Zd = copy(Z)
    ym = zeros(n); Zm = zeros(n, size(Z, 2))
    i = 1
    while i <= n
        j = i
        while j < n && bin[j+1] == bin[i]
            j += 1
        end
        r = i:j
        my = sum(view(y, r)) / length(r); mz = sum(view(Z, r, :); dims = 1) ./ length(r)
        yd[r] .-= my; Zd[r, :] .-= mz
        ym[r] .= my; Zm[r, :] .= mz
        i = j + 1
    end
    keep = noncollinear(Zd)
    beta = zeros(size(Z, 2))
    isempty(keep) || (beta[keep] = (Zd[:, keep]' * Zd[:, keep]) \ (Zd[:, keep]' * yd))
    return ym .+ (Z .- Zm) * beta
end

StatsAPI.nobs(m::RDPlot) = m.N

@recipe function f(m::RDPlot)
    legend --> :bottomright
    xguide --> m.runningvar
    yguide --> m.depvar
    if m.ci > 0
        if m.shade
            for side in (m.bins.id .< 0, m.bins.id .> 0)
                @series begin
                    seriestype := :path
                    fillrange := m.bins.ci_r[side]
                    fillalpha --> 0.3
                    linewidth := 0
                    label := ""
                    m.bins.mean_bin[side], m.bins.ci_l[side]
                end
            end
        else
            @series begin
                seriestype := :scatter
                markershape := :none
                markersize := 0
                yerror := (m.bins.mean_y .- m.bins.ci_l, m.bins.ci_r .- m.bins.mean_y)
                label := ""
                m.bins.mean_bin, m.bins.mean_y
            end
        end
    end
    @series begin
        seriestype := :scatter
        label --> "Sample average within bin"
        markersize --> 3
        m.bins.mean_bin, m.bins.mean_y
    end
    for side in (:left, :right)
        @series begin
            seriestype := :path
            label := side === :left ? "Polynomial fit of order $(m.p)" : ""
            linecolor --> :black
            k = m.curve.side .== side
            m.curve.x[k], m.curve.y[k]
        end
    end
    @series begin
        seriestype := :vline
        label := ""
        linecolor --> :black
        [m.c]
    end
end
