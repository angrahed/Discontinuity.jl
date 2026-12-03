# rdrobust: local-polynomial RD estimates with conventional, bias-corrected and robust
# inference (rdrobust.ado). Ported from the Stata package rdrobust 11.1.1 by Calonico,
# Cattaneo, Farrell and Titiunik (GPL-3).

"""
    RDRobust

The result of [`rdrobust`](@ref). Its fields carry what Stata's `rdrobust` leaves in `e()`,
under the same names: the point estimates `tau_cl` (conventional) and `tau_bc`
(bias-corrected), their standard errors `se_tau_cl` and `se_tau_rb` (robust), the
bandwidths `h_l`, `h_r`, `b_l`, `b_r`, the sample sizes `N`, `N_l`, `N_h_l`, ..., the
intervals `ci_l_rb`, `ci_r_rb`, ..., the p-values `pv_cl`, `pv_bc`, `pv_rb`, and the
matrices `beta_Y_p_l`, `V_cl_l`, `coef_covs`, ... A fuzzy design adds the first stage's
`tau_T_cl`, `tau_T_bc`, `se_tau_T_cl`, `se_tau_T_rb`, ...

`coef`, `stderror`, `vcov`, `confint` and `coeftable` give the three rows of Stata's
`e(b)` and `e(V)`: conventional, bias-corrected (with the conventional standard error) and
robust.
"""
struct RDRobust <: StatsAPI.StatisticalModel
    depvar::String
    runningvar::String
    fuzzyvar::String
    covs::Vector{String}
    clustvar::String
    weightvar::String
    c::Float64
    p::Int
    q::Int
    deriv::Int
    kernel::String
    bwselect::String
    vce_select::String
    vce_type::String
    level::Float64
    scalepar::Float64
    scaleregul::Float64
    masspoints::Symbol
    masspoints_found::Bool
    N::Int
    N_l::Int
    N_r::Int
    N_h_l::Int
    N_h_r::Int
    N_b_l::Int
    N_b_r::Int
    M_l::Int
    M_r::Int
    g_l::Int
    g_r::Int
    n_clust::Int
    h_l::Float64
    h_r::Float64
    b_l::Float64
    b_r::Float64
    tau_cl::Float64
    tau_bc::Float64
    se_tau_cl::Float64
    se_tau_rb::Float64
    tau_cl_l::Float64
    tau_cl_r::Float64
    tau_bc_l::Float64
    tau_bc_r::Float64
    bias_l::Float64
    bias_r::Float64
    ci_l_cl::Float64
    ci_r_cl::Float64
    ci_l_rb::Float64
    ci_r_rb::Float64
    pv_cl::Float64
    pv_bc::Float64
    pv_rb::Float64
    tau_T_cl::Float64
    tau_T_bc::Float64
    se_tau_T_cl::Float64
    se_tau_T_rb::Float64
    tau_T_cl_l::Float64
    tau_T_cl_r::Float64
    tau_T_bc_l::Float64
    tau_T_bc_r::Float64
    beta_Y_p_l::Vector{Float64}
    beta_Y_p_r::Vector{Float64}
    beta_T_p_l::Vector{Float64}
    beta_T_p_r::Vector{Float64}
    coef_covs::Matrix{Float64}
    V_cl_l::Matrix{Float64}
    V_cl_r::Matrix{Float64}
    V_rb_l::Matrix{Float64}
    V_rb_r::Matrix{Float64}
    range_l::Float64
    range_r::Float64
    sharpbw::Bool
    perf_comp::Bool
    display::Symbol                  # :default, :all or :detail
end

"""
    rdrobust(table, y, x; c = 0, kwargs...)
    rdrobust(y::AbstractVector, x::AbstractVector; c = 0, kwargs...)

Local-polynomial estimates of the effect at the cutoff `c` of a regression-discontinuity
design, with robust bias-corrected confidence intervals (Calonico, Cattaneo and Titiunik,
2014) and data-driven bandwidths. A port of Stata's `rdrobust` 11.1.1; the keywords are its
options.

- `fuzzy`: the treatment column of a fuzzy design; `sharpbw = true` selects the bandwidths
  as in a sharp design.
- `deriv`: the derivative to estimate (1 for a kink design). `p` (default 1, or `deriv + 1`)
  and `q` (default `p + 1`) are the orders of the main and bias-correction polynomials.
- `h`, `b`: the main and bias bandwidths, one number or `(left, right)`; `rho` sets
  `b = h / rho`. Without `h` the bandwidths are selected by `bwselect` (`:mserd`,
  `:msetwo`, `:msesum`, `:msecomb1`, `:msecomb2`, `:cerrd`, `:certwo`, `:cersum`,
  `:cercomb1`, `:cercomb2`).
- `covs`: covariates (column names, or a vector or matrix with the vector method);
  `covs_drop` (`:pinv`, `:invsym`, `:off`) sets how collinear ones are handled.
- `kernel`: `:triangular`, `:epanechnikov` or `:uniform`. `weights`: positive weights.
- `vce`: `:nn` (nearest neighbours, `nnmatch` of them, default 3), `:hc0` to `:hc3`, or with
  `cluster` set, `:cr1`, `:cr2` or `:cr3`.
- `level` (95), `scalepar` (1), `scaleregul` (1), `masspoints` (`:adjust`, `:check`, `:off`),
  `bwcheck`, `bwrestrict` (true), `stdvars` (true), `vleverage` (false).
- `all = true` shows the conventional, bias-corrected and robust rows; `detail = true` the
  conventional and robust ones.
"""
function rdrobust(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                  fuzzy = nothing, covs = nothing, cluster = nothing, weights = nothing, kwargs...)
    yv, xv, tv, Z, cv, wv, names = tablecolumns(table, y, x, fuzzy, covs, cluster, weights)
    return rdrobust_fit(yv, xv, tv, Z, cv, wv, names; kwargs...)
end

function rdrobust(y::AbstractVector, x::AbstractVector; fuzzy = nothing, covs = nothing, cluster = nothing,
                  weights = nothing, covnames = nothing, kwargs...)
    Z = covariatecolumns(covs)
    zn = Z === nothing ? String[] : covnames === nothing ? ["z$j" for j in eachindex(Z)] : String.(covnames)
    names = (yname = "y", xname = "x", tname = fuzzy === nothing ? "" : "t", znames = zn,
             clname = cluster === nothing ? "" : "cluster", wname = weights === nothing ? "" : "weights")
    return rdrobust_fit(y, x, fuzzy, Z, cluster, weights, names; kwargs...)
end

function rdrobust_fit(y, x, fuzzy, Z, cluster, weights, names;
                      c::Real = 0, deriv::Integer = 0, p::Union{Nothing,Integer} = nothing,
                      q::Union{Nothing,Integer} = nothing, h = nothing, b = nothing, rho::Real = 0,
                      covs_drop = :pinv, kernel = :triangular, bwselect = nothing, vce = nothing,
                      nnmatch::Integer = 3, level::Real = 95, scalepar::Real = 1, scaleregul::Real = 1,
                      masspoints = :adjust, bwcheck::Integer = 0, bwrestrict::Bool = true, stdvars::Bool = true,
                      sharpbw::Bool = false, vleverage::Bool = false, all::Bool = false, detail::Bool = false,
                      checks::Bool = true)
    kernel = kernelname(kernel)
    masspoints = masspointsname(masspoints)
    covs_drop = covsdropname(covs_drop)
    vc = vcechoice(vce, cluster !== nothing, names.clname)
    hs = sides(h, "h"); bs = sides(b, "b")
    c = Float64(c)
    deriv = Int(deriv)
    p = p === nothing ? (deriv > 0 && q === nothing ? deriv + 1 : 1) : Int(p)
    q = q === nothing ? p + 1 : Int(q)

    inp = rdinput(y, x, fuzzy, Z, cluster, weights, names; covs_drop,
                  sortx = vc.select === :nn || masspoints in (:check, :adjust), nn = vc.select === :nn)
    X = inp.x
    N = length(X)
    N == 0 && fail("no rows without a missing value")
    x_min, x_max = extrema(X)
    range_l = abs(c - x_min); range_r = abs(x_max - c)

    manual = hs !== nothing
    selector = manual ? :manual : bwselect === nothing ? :mserd : selectorname(bwselect)
    if manual
        bs === nothing && (bs = hs)
        if rho > 0
            bs !== nothing && b !== nothing && @info "Both b and rho were given; rho takes precedence and b is ignored (b = h / rho)."
            bs = (hs[1] / rho, hs[2] / rho)
        end
    end

    # Error checks (rdrobust.ado, lines 343 to 440).
    if checks
        (c <= x_min || c >= x_max) && fail("c should be set within the range of $(inp.xname)")
        if N < 20 && !manual
            @warn "Not enough observations to perform bandwidth calculations. Using the maximum distance from the cutoff for h."
            r = max(range_l, range_r)
            manual = true; selector = :manual
            hs = (r, r)
            bs = rho > 0 ? (r / rho, r / rho) : b === nothing ? (r, r) : bs
        end
        (p < 0 || q <= 0 || deriv < 0 || nnmatch <= 0) && fail("p, q, deriv and nnmatch should be positive")
        p >= q && fail("q should be higher than p")
        deriv > p && fail("deriv can not be higher than p")
        (level >= 100 || level <= 0) && fail("level should be a number in (0, 100)")
        rho < 0 && fail("rho should be strictly positive")
        bwcheck < 0 && fail("bwcheck must be a non-negative integer (0 = unset)")
    end
    M0_l = length(unique(X[X .< c])); M0_r = length(unique(X[X .>= c]))
    if min(M0_l, M0_r) < q + 1
        fail("Not enough distinct running-variable values on the $(M0_l < q + 1 ? "left" : "right") side of " *
             "the cutoff ($(min(M0_l, M0_r))) to fit a polynomial of order q = $q.")
    end

    il = leftrows(X, c); ir = rightrows(X, c)
    T = inp.t
    perf_comp = false
    if !isempty(T)
        T_l = T[il]; T_r = T[ir]
        vl = stata_var(T_l); vr = stata_var(T_r)
        if vl == 0 && vr == 0 && abs(sum(T_l) / length(T_l) - sum(T_r) / length(T_r)) < SQRT_EPS
            fail("Fuzzy RD: first-stage variable has no variation and no jump at the cutoff. The fuzzy estimator is not identified.")
        end
        (vl == 0 || vr == 0) && (perf_comp = true)
    end
    g_l = isempty(inp.cl) ? 0 : length(unique(inp.cl[il]))
    g_r = isempty(inp.cl) ? 0 : length(unique(inp.cl[ir]))
    M_l, M_r = M0_l, M0_r
    masspoints_found = false
    covs_drop_coll = size(inp.z, 2) == 0 ? 0 : covs_drop === :invsym ? 1 : covs_drop === :pinv ? 2 : 0

    Xe = X; Ye = inp.y
    if !manual
        o = BWOptions(c, p, q, deriv, kernel, vc, Int(nnmatch), Float64(scaleregul), masspoints, Int(bwcheck),
                      bwrestrict, stdvars, covs_drop_coll)
        sel = select_bandwidths(inp, o; families = families(selector), sharp = perf_comp || sharpbw)
        hs = sel.h[selector]; bs = sel.b[selector]
        rho > 0 && (bs = (hs[1] / rho, hs[2] / rho))
        masspoints_found = sel.masspoints_found
        # The selection divided x and y by their standard deviations and multiplied them
        # back; Stata estimates with what came back.
        if stdvars
            Xe = (X ./ sel.x_sd) .* sel.x_sd
            Ye = (inp.y ./ sel.y_sd) .* sel.y_sd
        end
    end

    est = rd_estimate(inp, Xe, Ye, c, p, q, deriv, hs, bs, kernel, vc, Int(nnmatch), Float64(scalepar),
                      covs_drop_coll, vleverage, g_l, g_r)

    quant = -norminvcdf(abs((1 - level / 100) / 2))
    tau_cl, tau_bc, se_cl, se_rb = est.tau_cl, est.tau_bc, est.se_tau_cl, est.se_tau_rb
    pv(z) = 2 * normcdf(-abs(z))
    bwname = selector === :manual ? "Manual" : String(selector)
    return RDRobust(inp.yname, inp.xname, inp.tname, inp.znames, inp.clname, inp.wname,
                    c, p, q, deriv, kernellabel(kernel), bwname, vc.raw, vc.label, Float64(level),
                    Float64(scalepar), Float64(scaleregul), masspoints, masspoints_found,
                    N, length(il), length(ir), est.N_h_l, est.N_h_r, est.N_b_l, est.N_b_r, M_l, M_r,
                    g_l, g_r, g_l + g_r, hs[1], hs[2], bs[1], bs[2],
                    tau_cl, tau_bc, se_cl, se_rb, est.tau_Y_cl_l, est.tau_Y_cl_r, est.tau_Y_bc_l, est.tau_Y_bc_r,
                    est.bias_l, est.bias_r,
                    tau_cl - quant * se_cl, tau_cl + quant * se_cl, tau_bc - quant * se_rb, tau_bc + quant * se_rb,
                    pv(tau_cl / se_cl), pv(tau_bc / se_cl), pv(tau_bc / se_rb),
                    est.tau_T_cl, est.tau_T_bc, est.se_tau_T_cl, est.se_tau_T_rb,
                    est.tau_T_cl_l, est.tau_T_cl_r, est.tau_T_bc_l, est.tau_T_bc_r,
                    est.beta_Y_p_l, est.beta_Y_p_r, est.beta_T_p_l, est.beta_T_p_r, est.gamma_p,
                    est.V_Y_cl_l, est.V_Y_cl_r, est.V_Y_bc_l, est.V_Y_bc_r,
                    range_l, range_r, sharpbw && !isempty(T), perf_comp,
                    all ? :all : detail ? :detail : :default)
end

# The estimation and inference block of rdrobust.ado (lines 777 to 1103).
function rd_estimate(inp::RDInput, X, Y, c, p, q, deriv, hs, bs, kernel, vc::VCEChoice, nnmatch, scalepar,
                     covs_drop_coll, vleverage, g_l, g_r)
    h_l, h_r = hs; b_l, b_r = bs
    il = leftrows(X, c); ir = rightrows(X, c)
    fuzzy = !isempty(inp.t)
    dT = fuzzy ? 1 : 0
    dZ = size(inp.z, 2)
    clustered = !isempty(inp.cl)
    weighted = !isempty(inp.w)
    vce = vc.select
    crmethod = vc.crmethod

    function side(rows, h, b)
        Xs = X[rows]
        w_h = kweight(Xs, c, h, kernel); w_b = kweight(Xs, c, b, kernel)
        if weighted
            w_h .*= inp.w[rows]; w_b .*= inp.w[rows]
        end
        return (; Xs, w_h, w_b)
    end
    L = side(il, h_l, b_l); R = side(ir, h_r, b_r)

    if clustered
        gh_l = length(unique(inp.cl[il][kweight(X[il], c, h_l, kernel) .> 0]))
        gh_r = length(unique(inp.cl[ir][kweight(X[ir], c, h_r, kernel) .> 0]))
        if min(gh_l, gh_r) <= p + 1
            @warn "Only $gh_l (left) and $gh_r (right) clusters within the bandwidth. With p+1 = $(p + 1) or fewer " *
                  "clusters on a side, cluster-robust inference may be unreliable and the estimated variance may be degenerate."
        elseif min(gh_l, gh_r) < 10
            @warn "Only $gh_l (left) and $gh_r (right) clusters within the bandwidth. Cluster-robust standard " *
                  "errors are unreliable with fewer than 10 clusters on a side."
        end
    end

    N_h_l = count(>(0), L.w_h); N_b_l = count(>(0), L.w_b)
    N_h_r = count(>(0), R.w_h); N_b_r = count(>(0), R.w_b)
    if length(unique(L.Xs[L.w_h .> 0])) < p + 1 || length(unique(R.Xs[R.w_h .> 0])) < p + 1 ||
       length(unique(L.Xs[L.w_b .> 0])) < q + 1 || length(unique(R.Xs[R.w_b .> 0])) < q + 1
        fail("Not enough distinct running-variable values with positive weight to fit the requested polynomials on each side of the cutoff.")
    end
    (N_h_l < 10 || N_h_r < 10 || N_b_l < 10 || N_b_r < 10) &&
        @warn "Estimates might be unreliable due to low number of effective observations."

    # One side's fits, on the rows within the larger of its two bandwidths.
    function sidefit(rows, S, h, b)
        ind = h > b ? findall(>(0), S.w_h) : findall(>(0), S.w_b)
        eX = S.Xs[ind]; W_h = S.w_h[ind]; W_b = S.w_b[ind]
        eY = Y[rows][ind]
        eT = fuzzy ? inp.t[rows][ind] : Float64[]
        eZ = inp.z[rows, :][ind, :]
        eC = clustered ? inp.cl[rows][ind] : Int[]
        edups = vce === :nn ? inp.dups[rows][ind] : Int[]
        edupsid = vce === :nn ? inp.dupsid[rows][ind] : Int[]
        u = (eX .- c) ./ h
        R_q = vandermonde(eX, c, q)
        R_p = R_q[:, 1:p+1]
        Lv = vec(quadcross(R_p .* W_h, u .^ (p + 1)))
        invG_q = cholinv(quadcross(R_q, W_b, R_q))
        invG_p = cholinv(quadcross(R_p, W_h, R_p))
        (invG_q === nothing || invG_p === nothing) &&
            fail("Invertibility problem: check variability of running variable around cutoff. Try checking for mass points with masspoints = :check.")
        Q_q = R_p .* W_h .- h^(p + 1) .* (((R_q * invG_q)[:, p+2] .* W_b) * Lv')
        D = hcat(eY, fuzzy ? eT : zeros(length(ind), 0), eZ)
        beta_p = invG_p * quadcross(R_p .* W_h, D)
        beta_q = invG_q * quadcross(R_q .* W_b, D)
        beta_bc = invG_p * quadcross(Q_q, D)
        return (; eX, eY, eT, eZ, eC, edups, edupsid, W_h, W_b, R_q, R_p, invG_q, invG_p, Q_q, D,
                beta_p, beta_q, beta_bc)
    end
    FL = sidefit(il, L, h_l, b_l); FR = sidefit(ir, R, h_r, b_r)
    beta_p = FR.beta_p - FL.beta_p
    beta_bc = FR.beta_bc - FL.beta_bc
    f = factorial(deriv)
    k = deriv + 1
    colsZ = (2 + dT):(1 + dT + dZ)

    tau_T_cl = tau_T_bc = tau_T_cl_l = tau_T_cl_r = tau_T_bc_l = tau_T_bc_r = NaN
    beta_T_p_l = Float64[]; beta_T_p_r = Float64[]
    gamma_p = zeros(0, 0)
    sV_T = Float64[]
    if dZ == 0
        tau_Y_cl = scalepar * f * beta_p[k, 1]
        tau_Y_bc = scalepar * f * beta_bc[k, 1]
        s_Y = [1.0]
        tau_Y_cl_l = scalepar * f * FL.beta_p[k, 1]; tau_Y_cl_r = scalepar * f * FR.beta_p[k, 1]
        tau_Y_bc_l = scalepar * f * FL.beta_bc[k, 1]; tau_Y_bc_r = scalepar * f * FR.beta_bc[k, 1]
        bias_l = tau_Y_cl_l - tau_Y_bc_l
        bias_r = tau_Y_cl_r - tau_Y_bc_r
        beta_Y_p_l = scalepar * f .* FL.beta_p[:, 1]
        beta_Y_p_r = scalepar * f .* FR.beta_p[:, 1]
        tau_cl, tau_bc = tau_Y_cl, tau_Y_bc
        if fuzzy
            tau_T_cl = f * beta_p[k, 2]
            tau_T_bc = f * beta_bc[k, 2]
            beta_T_p_l = f .* FL.beta_p[:, 2]; beta_T_p_r = f .* FR.beta_p[:, 2]
            s_Y = [1 / tau_T_cl, -(tau_Y_cl / tau_T_cl^2)]
            B_F = [tau_Y_cl - tau_Y_bc, tau_T_cl - tau_T_bc]
            tau_cl = tau_Y_cl / tau_T_cl
            tau_bc = tau_cl - dot(s_Y, B_F)
            sV_T = [0.0, 1.0]
            tau_T_cl_l = f * FL.beta_p[k, 2]; tau_T_cl_r = f * FR.beta_p[k, 2]
            tau_T_bc_l = f * FL.beta_bc[k, 2]; tau_T_bc_r = f * FR.beta_bc[k, 2]
            bias_l = dot(s_Y, [tau_Y_cl_l - tau_Y_bc_l, tau_T_cl_l - tau_T_bc_l])
            bias_r = dot(s_Y, [tau_Y_cl_r - tau_Y_bc_r, tau_T_cl_r - tau_T_bc_r])
        end
    else
        U_l = quadcross(FL.R_p .* FL.W_h, FL.D); U_r = quadcross(FR.R_p .* FR.W_h, FR.D)
        ZWD_l = quadcross(FL.eZ, FL.W_h, FL.D); ZWD_r = quadcross(FR.eZ, FR.W_h, FR.D)
        UiGU_l = quadcross(U_l[:, colsZ], FL.invG_p * U_l); UiGU_r = quadcross(U_r[:, colsZ], FR.invG_p * U_r)
        ZWZ = (ZWD_r[:, colsZ] - UiGU_r[:, colsZ]) + (ZWD_l[:, colsZ] - UiGU_l[:, colsZ])
        ZWY = (ZWD_r[:, 1:1+dT] - UiGU_r[:, 1:1+dT]) + (ZWD_l[:, 1:1+dT] - UiGU_l[:, 1:1+dT])
        gamma_p = covariate_coefficients(ZWZ, ZWY, covs_drop_coll)
        s_Y = vcat(1.0, -gamma_p[:, 1])
        if !fuzzy
            tau_cl = scalepar * f * dot(s_Y, beta_p[k, :])
            tau_bc = scalepar * f * dot(s_Y, beta_bc[k, :])
            tau_Y_cl_l = scalepar * f * dot(s_Y, FL.beta_p[k, :]); tau_Y_cl_r = scalepar * f * dot(s_Y, FR.beta_p[k, :])
            tau_Y_bc_l = scalepar * f * dot(s_Y, FL.beta_bc[k, :]); tau_Y_bc_r = scalepar * f * dot(s_Y, FR.beta_bc[k, :])
            bias_l = tau_Y_cl_l - tau_Y_bc_l
            bias_r = tau_Y_cl_r - tau_Y_bc_r
            beta_Y_p_l = scalepar * f .* (FL.beta_p * s_Y)
            beta_Y_p_r = scalepar * f .* (FR.beta_p * s_Y)
        else
            s_T = vcat(1.0, -gamma_p[:, 2])
            sV_T = vcat(0.0, 1.0, -gamma_p[:, 2])
            yrow(B) = vcat(B[k, 1], B[k, colsZ])
            trow(B) = vcat(B[k, 2], B[k, colsZ])
            tau_Y_cl = scalepar * f * dot(s_Y, yrow(beta_p))
            tau_Y_cl_l = scalepar * f * dot(s_Y, yrow(FL.beta_p)); tau_Y_cl_r = scalepar * f * dot(s_Y, yrow(FR.beta_p))
            tau_Y_bc = scalepar * f * dot(s_Y, yrow(beta_bc))
            tau_Y_bc_l = scalepar * f * dot(s_Y, yrow(FL.beta_bc)); tau_Y_bc_r = scalepar * f * dot(s_Y, yrow(FR.beta_bc))
            tau_T_cl = f * dot(s_T, trow(beta_p))
            tau_T_cl_l = f * dot(s_T, trow(FL.beta_p)); tau_T_cl_r = f * dot(s_T, trow(FR.beta_p))
            tau_T_bc = f * dot(s_T, trow(beta_bc))
            tau_T_bc_l = f * dot(s_T, trow(FL.beta_bc)); tau_T_bc_r = f * dot(s_T, trow(FR.beta_bc))
            beta_Y_p_l = scalepar * f .* (hcat(FL.beta_p[:, 1], FL.beta_p[:, colsZ]) * s_Y)
            beta_Y_p_r = scalepar * f .* (hcat(FR.beta_p[:, 1], FR.beta_p[:, colsZ]) * s_Y)
            beta_T_p_l = f .* (hcat(FL.beta_p[:, 2], FL.beta_p[:, colsZ]) * s_T)
            beta_T_p_r = f .* (hcat(FR.beta_p[:, 2], FR.beta_p[:, colsZ]) * s_T)
            B_F = [tau_Y_cl - tau_Y_bc, tau_T_cl - tau_T_bc]
            s2 = [1 / tau_T_cl, -(tau_Y_cl / tau_T_cl^2)]
            tau_cl = tau_Y_cl / tau_T_cl
            tau_bc = tau_cl - dot(s2, B_F)
            bias_l = dot(s2, [tau_Y_cl_l - tau_Y_bc_l, tau_T_cl_l - tau_T_bc_l])
            bias_r = dot(s2, [tau_Y_cl_r - tau_Y_bc_r, tau_T_cl_r - tau_T_bc_r])
            s_Y = vcat(1 / tau_T_cl, -(tau_Y_cl / tau_T_cl^2),
                       -(1 / tau_T_cl) .* gamma_p[:, 1] .+ (tau_Y_cl / tau_T_cl^2) .* gamma_p[:, 2])
        end
    end

    # The variance (rdrobust.ado, lines 1022 to 1103).
    d = dT + dZ
    function residuals(F)
        hii_p = Float64[]; hii_q = Float64[]
        pred_p = zeros(0, 0); pred_q = zeros(0, 0)
        if vce in (:hc0, :hc1, :hc2, :hc3)
            pred_p = F.R_p * F.beta_p
            pred_q = F.R_q * F.beta_q
            if vce in (:hc2, :hc3)
                hii_p = vec(sum((F.R_p * F.invG_p) .* (F.R_p .* F.W_h); dims = 2))
                hii_q = vleverage ? hii_p : vec(sum((F.R_q * F.invG_q) .* (F.R_q .* F.W_b); dims = 2))
            end
        end
        res_h = rd_res(F.eX, F.eY, F.eT, F.eZ, pred_p, hii_p, vce, nnmatch, F.edups, F.edupsid, p + 1)
        res_b = vce === :nn ? res_h : rd_res(F.eX, F.eY, F.eT, F.eZ, pred_q, hii_q, vce, nnmatch, F.edups, F.edupsid, q + 1)
        return res_h, res_b
    end
    rh_l, rb_l = residuals(FL); rh_r, rb_r = residuals(FR)
    cr2 = crmethod in (:crv2, :crv3)
    function variances(F, res_h, res_b, s)
        sqrtRX = cr2 ? F.R_p .* sqrt.(F.W_h) : nothing
        V_cl = F.invG_p * rd_vce(d, s, F.R_p .* F.W_h, res_h, F.eC, crmethod, cr2 ? F.invG_p : nothing, sqrtRX, 0) * F.invG_p
        V_bc = if cr2 && clustered
            F.invG_p * rd_vce_qq_cluster(F.Q_q, F.R_q, F.W_b, F.invG_q, res_b, F.eC, d, s, crmethod) * F.invG_p
        else
            F.invG_p * rd_vce(d, s, F.Q_q, res_b, F.eC, :cr1, nothing, nothing, q + 1) * F.invG_p
        end
        return V_cl, V_bc
    end
    V_Y_cl_l, V_Y_bc_l = variances(FL, rh_l, rb_l, s_Y)
    V_Y_cl_r, V_Y_bc_r = variances(FR, rh_r, rb_r, s_Y)
    V_tau_cl = scalepar^2 * f^2 * (V_Y_cl_l + V_Y_cl_r)[k, k]
    V_tau_rb = scalepar^2 * f^2 * (V_Y_bc_l + V_Y_bc_r)[k, k]
    se_tau_T_cl = se_tau_T_rb = NaN
    if fuzzy
        V_T_cl_l, V_T_bc_l = variances(FL, rh_l, rb_l, sV_T)
        V_T_cl_r, V_T_bc_r = variances(FR, rh_r, rb_r, sV_T)
        se_tau_T_cl = sqrt(f^2 * (V_T_cl_l + V_T_cl_r)[k, k])
        se_tau_T_rb = sqrt(f^2 * (V_T_bc_l + V_T_bc_r)[k, k])
    end
    return (; N_h_l, N_h_r, N_b_l, N_b_r, tau_cl, tau_bc, se_tau_cl = sqrt(V_tau_cl), se_tau_rb = sqrt(V_tau_rb),
            tau_Y_cl_l, tau_Y_cl_r, tau_Y_bc_l, tau_Y_bc_r, bias_l, bias_r,
            tau_T_cl, tau_T_bc, se_tau_T_cl, se_tau_T_rb, tau_T_cl_l, tau_T_cl_r, tau_T_bc_l, tau_T_bc_r,
            beta_Y_p_l, beta_Y_p_r, beta_T_p_l, beta_T_p_r, gamma_p,
            V_Y_cl_l, V_Y_cl_r, V_Y_bc_l, V_Y_bc_r)
end

# StatsAPI: the three rows of Stata's e(b) and e(V).
StatsAPI.coef(m::RDRobust) = [m.tau_cl, m.tau_bc, m.tau_bc]
StatsAPI.coefnames(::RDRobust) = ["Conventional", "Bias-corrected", "Robust"]
StatsAPI.stderror(m::RDRobust) = [m.se_tau_cl, m.se_tau_cl, m.se_tau_rb]
StatsAPI.vcov(m::RDRobust) = Matrix(Diagonal(stderror(m) .^ 2))
StatsAPI.nobs(m::RDRobust) = m.N
StatsAPI.responsename(m::RDRobust) = m.depvar
StatsAPI.dof(::RDRobust) = 1
function StatsAPI.confint(m::RDRobust; level::Real = m.level)
    z = norminvcdf(1 - (1 - level / 100) / 2)
    b = coef(m); se = stderror(m)
    return hcat(b .- z .* se, b .+ z .* se)
end
function StatsAPI.coeftable(m::RDRobust; level::Real = m.level)
    b = coef(m); se = stderror(m); z = b ./ se
    ci = confint(m; level)
    lv = isinteger(level) ? string(Int(level)) : string(level)
    return CoefTable(hcat(b, se, z, 2 .* normccdf.(abs.(z)), ci[:, 1], ci[:, 2]),
                     ["Coef.", "Std. Err.", "z", "Pr(>|z|)", "Lower $lv%", "Upper $lv%"], coefnames(m), 4, 3)
end

"""
    bws(m::RDRobust)

The bandwidths as Stata's `e(bws)`: rows h and b, columns left and right.
"""
bws(m::RDRobust) = [m.h_l m.h_r; m.b_l m.b_r]
