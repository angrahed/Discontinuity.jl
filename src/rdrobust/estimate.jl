# rdrobust: local-polynomial RD estimates with conventional, bias-corrected and robust inference
# (Calonico, Cattaneo and Titiunik 2014), the numbers of Stata's rdrobust 11.1.1.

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
2014) and data-driven bandwidths. The numbers are those of Stata's `rdrobust` 11.1.1, whose
options the keywords follow.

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
- `kernel`: `:triangular`, `:epanechnikov`, `:uniform`, or an [`RDKernel`](@ref).
  `weights`: positive weights.
- `vce`: `:nn` (nearest neighbours, `nnmatch` of them, default 3), `:hc0` to `:hc3`, or with
  `cluster` set, `:cr1`, `:cr2` or `:cr3`.
- `level` (95), `scalepar` (1), `scaleregul` (1), `masspoints` (`:adjust`, `:check`, `:off`),
  `bwcheck`, `bwrestrict` (true), `vleverage` (false). `stdvars` is accepted for Stata's
  sake: the selectors do not depend on the units of x and y, so it changes nothing.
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

function rdrobust_fit(y, x, fuzzy, Z, cluster, weights, names; covs_drop = :pinv, c::Real = 0, kwargs...)
    covs_drop = covsdropname(covs_drop)
    inp = rdinput(y, x, fuzzy, Z, cluster, weights, names; covs_drop, sortx = false, nn = false)
    isempty(inp.x) && fail("no rows without a missing value")
    return rdrobust_design(RDDesign(inp, Float64(c)), inp; covs_drop, kwargs...)
end

# rdrobust on a design already laid out (several outcomes share one; see the method for a
# vector of outcomes).
function rdrobust_design(D::RDDesign, inp::RDInput;
                         deriv::Integer = 0, p::Union{Nothing,Integer} = nothing,
                         q::Union{Nothing,Integer} = nothing, h = nothing, b = nothing, rho::Real = 0,
                         covs_drop::Symbol = :pinv, kernel = :triangular, bwselect = nothing, vce = nothing,
                         nnmatch::Integer = 3, level::Real = 95, scalepar::Real = 1, scaleregul::Real = 1,
                         masspoints = :adjust, bwcheck::Integer = 0, bwrestrict::Bool = true, stdvars::Bool = true,
                         sharpbw::Bool = false, vleverage::Bool = false, all::Bool = false, detail::Bool = false,
                         checks::Bool = true)
    kern = rdkernel(kernel)
    masspoints = masspointsname(masspoints)
    est, vce_raw, vce_label = rdvariance(vce, !isempty(inp.cl), inp.clname, nnmatch)
    hs = sides(h, "h"); bs = sides(b, "b")
    c = D.c
    deriv = Int(deriv)
    p = p === nothing ? (deriv > 0 && q === nothing ? deriv + 1 : 1) : Int(p)
    q = q === nothing ? p + 1 : Int(q)
    N = D.N
    fuzzy = D.dT == 1
    range_l = abs(c - D.x_min); range_r = abs(D.x_max - c)

    manual = hs !== nothing
    selector = manual ? :manual : bwselect === nothing ? :mserd : selectorname(bwselect)
    if manual
        bs === nothing && (bs = hs)
        if rho > 0
            b !== nothing && @info "Both b and rho were given; rho takes precedence and b is ignored (b = h / rho)."
            bs = (hs[1] / rho, hs[2] / rho)
        end
    end

    # Error checks (rdrobust.ado, lines 343 to 440).
    if checks
        (c <= D.x_min || c >= D.x_max) && fail("c should be set within the range of $(inp.xname)")
        if N < 20 && !manual
            @warn "Not enough observations to perform bandwidth calculations. Using the maximum distance from the cutoff for h."
            r = max(range_l, range_r)
            manual = true; selector = :manual
            hs = (r, r)
            bs = rho > 0 ? (r / rho, r / rho) : b === nothing ? (r, r) : bs
        end
        (p < 0 || q <= 0 || deriv < 0) && fail("p, q and deriv should be positive")
        p >= q && fail("q should be higher than p")
        deriv > p && fail("deriv can not be higher than p")
        (level >= 100 || level <= 0) && fail("level should be a number in (0, 100)")
        rho < 0 && fail("rho should be strictly positive")
        bwcheck < 0 && fail("bwcheck must be a non-negative integer (0 = unset)")
    end
    M_l = distinctvalues(D.left, length(D.left)); M_r = distinctvalues(D.right, length(D.right))
    if min(M_l, M_r) < q + 1
        fail("Not enough distinct running-variable values on the $(M_l < q + 1 ? "left" : "right") side of " *
             "the cutoff ($(min(M_l, M_r))) to fit a polynomial of order q = $q.")
    end
    perf_comp = fuzzy && compliance(D)
    coll = D.dZ == 0 ? 0 : covs_drop === :invsym ? 1 : covs_drop === :pinv ? 2 : 0
    masspoints_found = false
    if !manual
        o = BWOptions(p, q, deriv, kern, est, Float64(scaleregul), masspoints, Int(bwcheck), bwrestrict, coll)
        sel = select_bandwidths(D, o; families = families(selector), sharp = perf_comp || sharpbw)
        hs = sel.h[selector]; bs = sel.b[selector]
        rho > 0 && (bs = (hs[1] / rho, hs[2] / rho))
        masspoints_found = sel.masspoints_found
    end

    r = rd_estimate(D, p, q, deriv, hs, bs, kern, est, Float64(scalepar), coll, vleverage)

    quant = -norminvcdf(abs((1 - level / 100) / 2))
    tau_cl, tau_bc, se_cl, se_rb = r.tau_cl, r.tau_bc, r.se_tau_cl, r.se_tau_rb
    pv(z) = 2 * normcdf(-abs(z))
    g_l, g_r = D.left.G, D.right.G
    return RDRobust(inp.yname, inp.xname, inp.tname, inp.znames, inp.clname, inp.wname,
                    c, p, q, deriv, kernellabel(kern), selector === :manual ? "Manual" : String(selector),
                    vce_raw, vce_label, Float64(level), Float64(scalepar), Float64(scaleregul), masspoints,
                    masspoints_found, N, length(D.left), length(D.right), r.N_h_l, r.N_h_r, r.N_b_l, r.N_b_r,
                    M_l, M_r, g_l, g_r, g_l + g_r, hs[1], hs[2], bs[1], bs[2],
                    tau_cl, tau_bc, se_cl, se_rb, r.tau_Y_cl_l, r.tau_Y_cl_r, r.tau_Y_bc_l, r.tau_Y_bc_r,
                    r.bias_l, r.bias_r,
                    tau_cl - quant * se_cl, tau_cl + quant * se_cl, tau_bc - quant * se_rb, tau_bc + quant * se_rb,
                    pv(tau_cl / se_cl), pv(tau_bc / se_cl), pv(tau_bc / se_rb),
                    r.tau_T_cl, r.tau_T_bc, r.se_tau_T_cl, r.se_tau_T_rb,
                    r.tau_T_cl_l, r.tau_T_cl_r, r.tau_T_bc_l, r.tau_T_bc_r,
                    r.beta_Y_p_l, r.beta_Y_p_r, r.beta_T_p_l, r.beta_T_p_r, r.gamma_p,
                    r.V_Y_cl_l, r.V_Y_cl_r, r.V_Y_bc_l, r.V_Y_bc_r,
                    range_l, range_r, sharpbw && fuzzy, perf_comp,
                    all ? :all : detail ? :detail : :default)
end

# A fuzzy design's first stage: an error when it neither varies nor jumps, and true when one
# side complies perfectly, so that bandwidths are selected as in a sharp design.
function compliance(D::RDDesign)
    T_l = D.left.D[2, :]; T_r = D.right.D[2, :]
    vl = stata_var(T_l); vr = stata_var(T_r)
    if vl == 0 && vr == 0 && abs(sum(T_l) / length(T_l) - sum(T_r) / length(T_r)) < SQRT_EPS
        fail("Fuzzy RD: first-stage variable has no variation and no jump at the cutoff. The fuzzy estimator is not identified.")
    end
    return vl == 0 || vr == 0
end

# One side's fits: order p at h, order q at b, and the bias-corrected coefficients
# β_p - (h/b)^(p+1) G_p⁻¹ L β_q[p+1], all in the scaled basis of h. Then the same in powers
# of x - c.
function sidefits(s::Side, kern::RDKernel, h::Float64, b::Float64, p::Int, q::Int, nv::Int, covs::Bool)
    Mh = moments(s, kern, h, 2p + 1, p; cross = covs)
    Mb = moments(s, kern, b, 2q, q)
    vars = collect(1:nv)
    if distinctvalues(s, Mh.n) < p + 1 || distinctvalues(s, Mb.n) < q + 1
        fail("Not enough distinct running-variable values with positive weight to fit the requested polynomials on each side of the cutoff.")
    end
    Fp = lpfit(Mh, p, vars; fallback = false)
    Fq = lpfit(Mb, q, vars; fallback = false)
    (Fp === nothing || Fq === nothing) &&
        fail("Invertibility problem: check variability of running variable around cutoff. Try checking for mass points with masspoints = :check.")
    Lv = Mh.m[p+2:2p+2]
    bc = Fp.beta .- (h / b)^(p + 1) .* ((Fp.invG * Lv) * Fq.beta[p+2:p+2, :])
    powers = [h^k for k in 0:p]
    return (; s, h, b, Mh, Mb, Fp, Fq, Lv, beta_p = Fp.beta ./ powers, beta_bc = bc ./ powers)
end

# Estimation and inference (rdrobust.ado, lines 777 to 1103).
function rd_estimate(D::RDDesign, p, q, deriv, hs, bs, kern::RDKernel, est::RDVariance, scalepar, coll, vleverage)
    dT, dZ = D.dT, D.dZ
    nv = 1 + dT + dZ
    fuzzy = dT == 1
    FL, FR = bothsides(() -> sidefits(D.left, kern, hs[1], bs[1], p, q, nv, dZ > 0),
                       () -> sidefits(D.right, kern, hs[2], bs[2], p, q, nv, dZ > 0), D.N)
    N_h_l, N_b_l, N_h_r, N_b_r = FL.Mh.n, FL.Mb.n, FR.Mh.n, FR.Mb.n
    if est isa Clustered
        gh_l = length(unique(view(D.left.cl, 1:N_h_l))); gh_r = length(unique(view(D.right.cl, 1:N_h_r)))
        if min(gh_l, gh_r) <= p + 1
            @warn "Only $gh_l (left) and $gh_r (right) clusters within the bandwidth. With p+1 = $(p + 1) or fewer " *
                  "clusters on a side, cluster-robust inference may be unreliable and the estimated variance may be degenerate."
        elseif min(gh_l, gh_r) < 10
            @warn "Only $gh_l (left) and $gh_r (right) clusters within the bandwidth. Cluster-robust standard " *
                  "errors are unreliable with fewer than 10 clusters on a side."
        end
    end
    (N_h_l < 10 || N_h_r < 10 || N_b_l < 10 || N_b_r < 10) &&
        @warn "Estimates might be unreliable due to low number of effective observations."

    beta_p = FR.beta_p - FL.beta_p
    beta_bc = FR.beta_bc - FL.beta_bc
    f = factorial(deriv)
    k = deriv + 1
    colsZ = (2 + dT):nv
    tau_T_cl = tau_T_bc = tau_T_cl_l = tau_T_cl_r = tau_T_bc_l = tau_T_bc_r = NaN
    beta_T_p_l = Float64[]; beta_T_p_r = Float64[]
    gamma_p = zeros(0, 0)
    sV_T = Float64[]
    if dZ == 0
        s_Y = fuzzy ? [NaN, NaN] : [1.0]
        tau_Y_cl = scalepar * f * beta_p[k, 1]
        tau_Y_bc = scalepar * f * beta_bc[k, 1]
        tau_Y_cl_l = scalepar * f * FL.beta_p[k, 1]; tau_Y_cl_r = scalepar * f * FR.beta_p[k, 1]
        tau_Y_bc_l = scalepar * f * FL.beta_bc[k, 1]; tau_Y_bc_r = scalepar * f * FR.beta_bc[k, 1]
        beta_Y_p_l = scalepar * f .* FL.beta_p[:, 1]
        beta_Y_p_r = scalepar * f .* FR.beta_p[:, 1]
        tau_cl, tau_bc = tau_Y_cl, tau_Y_bc
        bias_l = tau_Y_cl_l - tau_Y_bc_l
        bias_r = tau_Y_cl_r - tau_Y_bc_r
        if fuzzy
            tau_T_cl = f * beta_p[k, 2]; tau_T_bc = f * beta_bc[k, 2]
            beta_T_p_l = f .* FL.beta_p[:, 2]; beta_T_p_r = f .* FR.beta_p[:, 2]
            tau_T_cl_l = f * FL.beta_p[k, 2]; tau_T_cl_r = f * FR.beta_p[k, 2]
            tau_T_bc_l = f * FL.beta_bc[k, 2]; tau_T_bc_r = f * FR.beta_bc[k, 2]
            s_Y = [1 / tau_T_cl, -(tau_Y_cl / tau_T_cl^2)]
            tau_cl = tau_Y_cl / tau_T_cl
            tau_bc = tau_cl - dot(s_Y, [tau_Y_cl - tau_Y_bc, tau_T_cl - tau_T_bc])
            bias_l = dot(s_Y, [tau_Y_cl_l - tau_Y_bc_l, tau_T_cl_l - tau_T_bc_l])
            bias_r = dot(s_Y, [tau_Y_cl_r - tau_Y_bc_r, tau_T_cl_r - tau_T_bc_r])
            sV_T = [0.0, 1.0]
        end
    else
        ZWZ_l, ZWY_l = covariateparts(FL.Mh, FL.Fp, 1:nv, 1 + dT)
        ZWZ_r, ZWY_r = covariateparts(FR.Mh, FR.Fp, 1:nv, 1 + dT)
        gamma_p = covariate_coefficients(ZWZ_r + ZWZ_l, ZWY_r + ZWY_l, coll)
        s_Y = vcat(1.0, -gamma_p[:, 1])
        yrow(B) = vcat(B[k, 1], B[k, colsZ])
        if !fuzzy
            tau_cl = scalepar * f * dot(s_Y, beta_p[k, :])
            tau_bc = scalepar * f * dot(s_Y, beta_bc[k, :])
            tau_Y_cl_l = scalepar * f * dot(s_Y, FL.beta_p[k, :]); tau_Y_cl_r = scalepar * f * dot(s_Y, FR.beta_p[k, :])
            tau_Y_bc_l = scalepar * f * dot(s_Y, FL.beta_bc[k, :]); tau_Y_bc_r = scalepar * f * dot(s_Y, FR.beta_bc[k, :])
            beta_Y_p_l = scalepar * f .* (FL.beta_p * s_Y)
            beta_Y_p_r = scalepar * f .* (FR.beta_p * s_Y)
            bias_l = tau_Y_cl_l - tau_Y_bc_l
            bias_r = tau_Y_cl_r - tau_Y_bc_r
        else
            s_T = vcat(1.0, -gamma_p[:, 2])
            sV_T = vcat(0.0, 1.0, -gamma_p[:, 2])
            trow(B) = vcat(B[k, 2], B[k, colsZ])
            tau_Y_cl = scalepar * f * dot(s_Y, yrow(beta_p))
            tau_Y_bc = scalepar * f * dot(s_Y, yrow(beta_bc))
            tau_Y_cl_l = scalepar * f * dot(s_Y, yrow(FL.beta_p)); tau_Y_cl_r = scalepar * f * dot(s_Y, yrow(FR.beta_p))
            tau_Y_bc_l = scalepar * f * dot(s_Y, yrow(FL.beta_bc)); tau_Y_bc_r = scalepar * f * dot(s_Y, yrow(FR.beta_bc))
            tau_T_cl = f * dot(s_T, trow(beta_p)); tau_T_bc = f * dot(s_T, trow(beta_bc))
            tau_T_cl_l = f * dot(s_T, trow(FL.beta_p)); tau_T_cl_r = f * dot(s_T, trow(FR.beta_p))
            tau_T_bc_l = f * dot(s_T, trow(FL.beta_bc)); tau_T_bc_r = f * dot(s_T, trow(FR.beta_bc))
            beta_Y_p_l = scalepar * f .* (hcat(FL.beta_p[:, 1], FL.beta_p[:, colsZ]) * s_Y)
            beta_Y_p_r = scalepar * f .* (hcat(FR.beta_p[:, 1], FR.beta_p[:, colsZ]) * s_Y)
            beta_T_p_l = f .* (hcat(FL.beta_p[:, 2], FL.beta_p[:, colsZ]) * s_T)
            beta_T_p_r = f .* (hcat(FR.beta_p[:, 2], FR.beta_p[:, colsZ]) * s_T)
            s2 = [1 / tau_T_cl, -(tau_Y_cl / tau_T_cl^2)]
            tau_cl = tau_Y_cl / tau_T_cl
            tau_bc = tau_cl - dot(s2, [tau_Y_cl - tau_Y_bc, tau_T_cl - tau_T_bc])
            bias_l = dot(s2, [tau_Y_cl_l - tau_Y_bc_l, tau_T_cl_l - tau_T_bc_l])
            bias_r = dot(s2, [tau_Y_cl_r - tau_Y_bc_r, tau_T_cl_r - tau_T_bc_r])
            s_Y = vcat(1 / tau_T_cl, -(tau_Y_cl / tau_T_cl^2),
                       -(1 / tau_T_cl) .* gamma_p[:, 1] .+ (tau_Y_cl / tau_T_cl^2) .* gamma_p[:, 2])
        end
    end

    # The variance (rdrobust.ado, lines 1022 to 1103): residuals over the rows within the
    # larger bandwidth, scores w r e for the conventional estimate and Q e for the
    # bias-corrected one.
    function variances(F, s)
        nres = max(F.Mh.n, F.Mb.n)
        vars = collect(1:nv)
        res_h = residuals(F.s, nres, vars, est, F.Fp, F.Fp, kern, p + 1)
        res_b = est isa NearestNeighbour ? res_h :
                residuals(F.s, nres, vars, est, F.Fq, vleverage ? F.Fp : F.Fq, kern, q + 1)
        sandwich(M) = unscale(F.Fp.invG * M * F.Fp.invG, F.h)
        V_cl = sandwich(meat(F.s, kern, F.h, p, combine(res_h, s), est, F.Fp.invG))
        V_bc = sandwich(biasmeat(F.s, kern, F.Fp, F.Fq, F.Lv, combine(res_b, s), est))
        return V_cl, V_bc
    end
    (V_Y_cl_l, V_Y_bc_l), (V_Y_cl_r, V_Y_bc_r) = bothsides(() -> variances(FL, s_Y), () -> variances(FR, s_Y), D.N)
    V_tau_cl = scalepar^2 * f^2 * (V_Y_cl_l + V_Y_cl_r)[k, k]
    V_tau_rb = scalepar^2 * f^2 * (V_Y_bc_l + V_Y_bc_r)[k, k]
    se_tau_T_cl = se_tau_T_rb = NaN
    if fuzzy
        (V_T_cl_l, V_T_bc_l), (V_T_cl_r, V_T_bc_r) = bothsides(() -> variances(FL, sV_T), () -> variances(FR, sV_T), D.N)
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
