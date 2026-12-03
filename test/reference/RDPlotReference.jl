# rdplot as it stood before its redesign (30 November 2026): the polynomial fits and the
# numbers of bins from matrices of powers, the bins found by searching. Kept, frozen, as a
# reference the tests compare the redesign with on data the Stata fixtures do not cover. It
# borrows the input handling and the numerical helpers from the package, which rdplot's
# redesign did not change.
module RDPlotReference

using LinearAlgebra
using StatsFuns: tdistinvcdf
using Discontinuity: RDPlot, tablecolumns, rdinput, kernelname, masspointsname, covsdropname, sides, stata_var,
                     kweight, cholinv, quadcross, covariate_coefficients, stata_pctile, noncollinear, kernellabel,
                     fail, stata_float

function rdplot(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                covs = nothing, weights = nothing, kwargs...)
    yv, xv, _, Z, _, wv, names = tablecolumns(table, y, x, nothing, covs, nothing, weights)
    return rdplot_fit(yv, xv, Z, wv, names; kwargs...)
end

const BINSELECTS = (:es, :esmv, :espr, :esmvpr, :qs, :qsmv, :qspr, :qsmvpr)

leftrows(x::Vector{Float64}, c::Float64) = findall(<(c), x)
rightrows(x::Vector{Float64}, c::Float64) = findall(>=(c), x)

function rangen(a::Float64, b::Float64, n::Int)
    n == 1 && return [a]
    step = (b - a) / (n - 1)
    out = [a + (i - 1) * step for i in 1:n]
    out[n] = b
    return out
end

function groupid(x::Vector{Float64}, at::Vector{Float64})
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

    inp = rdinput(y, x, nothing, Z, nothing, weights, names; covs_drop, sortx = true, nn = false)
    X = inp.x; Y = inp.y
    N = length(X)
    N == 0 && fail("no rows without a missing value")
    x_min, x_max = extrema(X)
    if support !== nothing
        length(support) == 2 || fail("support takes two numbers, (lo, hi)")
        support[1] < x_min && (x_min = Float64(support[1]))
        support[2] > x_max && (x_max = Float64(support[2]))
    end
    range_l = abs(c - x_min); range_r = abs(x_max - c)
    il = leftrows(X, c); ir = rightrows(X, c)
    n_l = length(il); n_r = length(ir); n = n_l + n_r
    x_l = X[il]; x_r = X[ir]; y_l = Y[il]; y_r = Y[ir]
    sd_l = sqrt(stata_var(y_l)); sd_r = sqrt(stata_var(y_r))
    hs = h === nothing ? (range_l, range_r) : sides(h, "h")
    n_h_l = count(v -> v < c && v >= c - hs[1], X)
    n_h_r = count(v -> v >= c && v <= c + hs[2], X)
    if checks
        (c <= x_min || c >= x_max) && fail("c should be set within the range of $(inp.xname)")
        (p < 0 || nb[1] < 0 || nb[2] < 0) && fail("p and nbins should be positive integers")
        n < 20 && fail("Not enough observations to perform bin calculations")
    end

    found = false
    if masspoints in (:check, :adjust)
        M_l = length(unique(x_l)); M_r = length(unique(x_r))
        if 1 - M_l / n_l >= 0.2 || 1 - M_r / n_r >= 0.2
            found = true
            if masspoints === :adjust
                bsel = bsel === :es ? :espr : bsel === :esmv ? :esmvpr : bsel === :qs ? :qspr : bsel === :qsmv ? :qsmvpr : bsel
            end
        end
    end

    powers(v, k) = reduce(hcat, [(v .- c) .^ j for j in 0:k]; init = zeros(length(v), 0))
    rp_l = powers(x_l, p); rp_r = powers(x_r, p)
    wh_l = kweight(x_l, c, hs[1] + 1e-8, kernel); wh_r = kweight(x_r, c, hs[2] + 1e-8, kernel)
    if !isempty(inp.w)
        wh_l .*= inp.w[il]; wh_r .*= inp.w[ir]
    end
    invG_l = cholinv(rp_l' * (wh_l .* rp_l)); invG_r = cholinv(rp_r' * (wh_r .* rp_r))
    (invG_l === nothing || invG_r === nothing) && fail("The polynomial of order $p cannot be fitted on one side of the cutoff.")
    dZ = size(inp.z, 2)
    gamma_p = Float64[]
    gammaZ = 0.0
    if dZ == 0
        coef_l = invG_l * (rp_l' * (wh_l .* y_l)); coef_r = invG_r * (rp_r' * (wh_r .* y_r))
    else
        z_l = inp.z[il, :]; z_r = inp.z[ir, :]
        d_l = hcat(y_l, z_l); d_r = hcat(y_r, z_r)
        U_l = quadcross(rp_l .* wh_l, d_l); U_r = quadcross(rp_r .* wh_r, d_r)
        beta_l = invG_l * U_l; beta_r = invG_r * U_r
        colsZ = 2:1+dZ
        ZWD_l = quadcross(z_l, wh_l, d_l); ZWD_r = quadcross(z_r, wh_r, d_r)
        UiGU_l = quadcross(U_l[:, colsZ], invG_l * U_l); UiGU_r = quadcross(U_r[:, colsZ], invG_r * U_r)
        ZWZ = (ZWD_r[:, colsZ] - UiGU_r[:, colsZ]) + (ZWD_l[:, colsZ] - UiGU_l[:, colsZ])
        ZWY = (ZWD_r[:, 1:1] - UiGU_r[:, 1:1]) + (ZWD_l[:, 1:1] - UiGU_l[:, 1:1])
        coll = covs_drop === :invsym ? 1 : covs_drop === :pinv ? 2 : 0
        gamma_p = vec(covariate_coefficients(ZWZ, ZWY, coll))
        s_Y = vcat(1.0, -gamma_p)
        coef_l = beta_l * s_Y; coef_r = beta_r * s_Y
        Symbol(covs_eval) === :mean && (gammaZ = dot(vec(sum(inp.z; dims = 1)) ./ N, gamma_p))
    end
    nplot = 500
    xp_l = rangen(c - hs[1], c, nplot); xp_r = rangen(c, c + hs[2], nplot)
    yp_l = powers(xp_l, p) * coef_l .+ gammaZ
    yp_r = powers(xp_r, p) * coef_r .+ gammaZ

    J = binnumbers(x_l, x_r, y_l, y_r, c, x_min, x_max, n)
    picks = Dict(:es => (J.es_hat_dw, J.es_hat_mv, J.es_hat_dw), :esmv => (J.es_hat_mv, J.es_hat_mv, J.es_hat_dw),
                 :espr => (J.es_chk_dw, J.es_chk_mv, J.es_chk_dw), :esmvpr => (J.es_chk_mv, J.es_chk_mv, J.es_chk_dw),
                 :qs => (J.qs_hat_dw, J.qs_hat_mv, J.qs_hat_dw), :qsmv => (J.qs_hat_mv, J.qs_hat_mv, J.qs_hat_dw),
                 :qspr => (J.qs_chk_dw, J.qs_chk_mv, J.qs_chk_dw), :qsmvpr => (J.qs_chk_mv, J.qs_chk_mv, J.qs_chk_dw))
    Jorig, Jmv, Jimse = picks[bsel]
    J_l, J_r = Jorig
    manual = nb[1] != 0 && nb[2] != 0
    manual && ((J_l, J_r) = nb)
    sd_l == 0 && (J_l = 1)
    sd_r == 0 && (J_r = 1)
    J_star_l = Int(round(sc[1] * J_l, RoundNearestTiesAway))
    J_star_r = Int(round(sc[2] * J_r, RoundNearestTiesAway))

    if bsel in (:es, :espr, :esmv, :esmvpr)
        binsL = rangen(x_min - 1e-8, c, J_star_l + 1)
        binsR = rangen(c, x_max + 1e-8, J_star_r + 1)
    else
        sl = sort(x_l); sr = sort(x_r)
        binsL = vcat(x_min - 1e-8, [stata_float(stata_pctile(sl, 100 * i / J_star_l)) for i in 1:J_star_l-1], c)
        binsR = vcat(c, [stata_float(stata_pctile(sr, 100 * i / J_star_r)) for i in 1:J_star_r-1], x_max + 1e-8)
    end
    bin_l = groupid(x_l, binsL); bin_r = groupid(x_r, binsR)
    (any(==(0), bin_l) || any(==(0), bin_r)) && fail("a row falls outside the bins")
    ids = vcat(bin_l .- (J_star_l + 1), bin_r)

    yb_l = y_l; yb_r = y_r
    if dZ > 0 && Symbol(covs_eval) === :mean
        yhat = stata_float.(binfitted(vcat(y_l, y_r), vcat(inp.z[il, :], inp.z[ir, :]), ids))
        yb_l = yhat[1:n_l]; yb_r = yhat[n_l+1:end]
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

    nrow = length(x)
    rowid = Vector{Union{Missing,Int}}(missing, nrow)
    hat = Vector{Union{Missing,Float64}}(missing, nrow)
    present_ids = Set(bid)
    for (k, r) in enumerate(inp.rows)
        id = ids[k]
        id in present_ids || continue
        rowid[r] = id
        coef = id < 0 ? coef_l : coef_r
        hat[r] = sum(((X[k] - c)^j) * coef[j+1] for j in 0:p)
    end

    return RDPlot(inp.yname, inp.xname, inp.znames, c, p, kernellabel(kernel), String(bsel), N, n_l, n_r, n_h_l, n_h_r,
                  hs[1], hs[2], J_star_l, J_star_r, Jimse, Jmv, manual, J_star_l / Jimse[1], J_star_r / Jimse[2],
                  sum(len_l) / J_star_l, sum(len_r) / J_star_r, stata_median(len_l), stata_median(len_r),
                  coef_l, coef_r, gamma_p, found, Float64(ci), shade, x_min, x_max, bins, curve, rowid, hat)
end

stata_median(v::Vector{Float64}) = (s = sort(v); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2] + s[n÷2+1]) / 2)

function binnumbers(x_l, x_r, y_l, y_r, c, x_min, x_max, n)
    powersof(xs, k) = reduce(hcat, [xs .^ (j - 1) for j in 1:k+1])
    k = 4
    while true
        ok = cholinv(powersof(x_l, k)' * powersof(x_l, k)) !== nothing &&
             cholinv(powersof(x_r, k)' * powersof(x_r, k)) !== nothing
        ok && break
        k == 2 && fail("The polynomial that chooses the number of bins cannot be fitted.")
        k -= 1
    end
    function side(xs, ys)
        rk = powersof(xs, k)
        invG = cholinv(rk' * rk)
        g1 = invG * (rk' * ys); g2 = invG * (rk' * ys .^ 2)
        m = length(xs)
        drk = reduce(hcat, [j .* xs .^ (j - 1) for j in 1:k])
        dx = xs[2:m] .- xs[1:m-1]; dy = ys[2:m] .- ys[1:m-1]
        xbar = (xs[2:m] .+ xs[1:m-1]) ./ 2
        rk_i = reduce(hcat, [xbar .^ (j - 1) for j in 1:k+1])
        drk_i = reduce(hcat, [j .* xbar .^ (j - 1) for j in 1:k])
        mu1_i = drk_i * g1[2:k+1]
        mu0_i = rk_i * g1; mu2_i = rk_i * g2
        mu0 = rk * g1; mu2 = rk * g2
        mu1 = drk * g1[2:k+1]
        v = stata_var(ys)
        s2_bar = mu2_i .- mu0_i .^ 2; s2_bar[s2_bar .< 0] .= v
        s2 = mu2 .- mu0 .^ 2; s2[s2 .< 0] .= v
        return (; m, mu1, mu1_i, dx, dy, s2_bar, s2, v)
    end
    L = side(x_l, y_l); R = side(x_r, y_r)
    B_es = ((c - x_min)^2 / (12n) * sum(L.mu1 .^ 2), (x_max - c)^2 / (12n) * sum(R.mu1 .^ 2))
    V_es_hat = ((0.5 / (c - x_min)) * sum(L.dx .* L.dy .^ 2), (0.5 / (x_max - c)) * sum(R.dx .* R.dy .^ 2))
    V_es_chk = ((1 / (c - x_min)) * sum(L.dx .* L.s2_bar), (1 / (x_max - c)) * sum(R.dx .* R.s2_bar))
    B_qs = (L.m^2 / (24n) * sum(L.dx .^ 2 .* L.mu1_i .^ 2), R.m^2 / (24n) * sum(R.dx .^ 2 .* R.mu1_i .^ 2))
    V_qs_hat = ((1 / (2L.m)) * sum(L.dy .^ 2), (1 / (2R.m)) * sum(R.dy .^ 2))
    V_qs_chk = ((1 / L.m) * sum(L.s2), (1 / R.m) * sum(R.s2))
    imse(B, V) = (ceilint((2B[1] / V[1] * n)^(1 / 3)), ceilint((2B[2] / V[2] * n)^(1 / 3)))
    mv(V) = (ceilint((L.v / V[1]) * (n / log(n)^2)), ceilint((R.v / V[2]) * (n / log(n)^2)))
    return (es_hat_dw = imse(B_es, V_es_hat), es_chk_dw = imse(B_es, V_es_chk),
            qs_hat_dw = imse(B_qs, V_qs_hat), qs_chk_dw = imse(B_qs, V_qs_chk),
            es_hat_mv = mv(V_es_hat), es_chk_mv = mv(V_es_chk), qs_hat_mv = mv(V_qs_hat), qs_chk_mv = mv(V_qs_chk))
end

ceilint(v::Float64) = isfinite(v) ? Int(ceil(v)) : fail("the number of bins is not defined (no variability in the data)")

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
        push!(vy, k > 1 ? stata_var(ys[i:j]) : NaN)
        i = j + 1
    end
    return (; id, N, mean_x = mx, mean_y = my, var = vy)
end

function binfitted(y::Vector{Float64}, Z::Matrix{Float64}, bin::Vector{Int})
    n = length(y)
    yd = copy(y); Zd = copy(Z)
    ym = zeros(n); Zm = zeros(n, size(Z, 2))
    for b in unique(bin)
        r = findall(==(b), bin)
        my = sum(y[r]) / length(r); mz = sum(Z[r, :]; dims = 1) ./ length(r)
        yd[r] .-= my; Zd[r, :] .-= mz
        ym[r] .= my; Zm[r, :] .= mz
    end
    keep = noncollinear(Zd)
    beta = zeros(size(Z, 2))
    isempty(keep) || (beta[keep] = (Zd[:, keep]' * Zd[:, keep]) \ (Zd[:, keep]' * yd))
    return ym .+ (Z .- Zm) * beta
end

end
