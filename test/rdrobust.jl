# Tests of rdrobust, rdbwselect and rdplot. The fixtures are Stata's (test/stata/rdrobust.do).

const RDFIX = readfixture("rdrobust.csv")

# Each spec of the do-file, as a Julia call.
# t1: treatment only to the right of the cutoff, so compliance is perfect on the left.
const SAMPLE1 = merge(SAMPLE, (; t1 = [x >= 0 ? t : 0 for (x, t) in zip(SAMPLE.x, SAMPLE.t)]))

const RDROBUST_SPECS = let S = SAMPLE, S1 = SAMPLE1
    d = Dict{String,Function}(
        "default" => () -> rdrobust(S, :y, :x),
        "p2" => () -> rdrobust(S, :y, :x; p = 2),
        "p0" => () -> rdrobust(S, :y, :x; p = 0),
        "p2q4" => () -> rdrobust(S, :y, :x; p = 2, q = 4),
        "epa" => () -> rdrobust(S, :y, :x; kernel = :epa),
        "uni" => () -> rdrobust(S, :y, :x; kernel = :uniform),
        "c02" => () -> rdrobust(S, :y, :x; c = 0.2),
        "level90" => () -> rdrobust(S, :y, :x; level = 90),
        "scalepar" => () -> rdrobust(S, :y, :x; scalepar = 2),
        "scaleregul0" => () -> rdrobust(S, :y, :x; scaleregul = 0),
        "stdvars_off" => () -> rdrobust(S, :y, :x; stdvars = false),
        "bwrestrict_off" => () -> rdrobust(S, :y, :x; bwrestrict = false),
        "bwcheck" => () -> rdrobust(S, :y, :x; bwcheck = 30),
        "all" => () -> rdrobust(S, :y, :x; all = true),
        "nn5" => () -> rdrobust(S, :y, :x; nnmatch = 5),
        "hc3_vlev" => () -> rdrobust(S, :y, :x; vce = :hc3, vleverage = true),
        "cluster" => () -> rdrobust(S, :y, :x; vce = :cluster, cluster = :cl),
        "hc2_cl" => () -> rdrobust(S, :y, :x; vce = :hc2, cluster = :cl),
        "h03" => () -> rdrobust(S, :y, :x; h = 0.3),
        "h0304" => () -> rdrobust(S, :y, :x; h = (0.3, 0.4)),
        "h03b05" => () -> rdrobust(S, :y, :x; h = 0.3, b = 0.5),
        "h03b0506" => () -> rdrobust(S, :y, :x; h = (0.3, 0.35), b = (0.5, 0.6)),
        "rho" => () -> rdrobust(S, :y, :x; rho = 0.8),
        "h03rho" => () -> rdrobust(S, :y, :x; h = 0.3, rho = 0.6),
        "h03_hc2" => () -> rdrobust(S, :y, :x; h = 0.3, vce = :hc2),
        "covs" => () -> rdrobust(S, :y, :x; covs = [:z1, :z2, :z3]),
        "covs_hc1" => () -> rdrobust(S, :y, :x; covs = [:z1, :z2, :z3], vce = :hc1),
        "covs_cr2" => () -> rdrobust(S, :y, :x; covs = [:z1, :z2], vce = :cr2, cluster = :cl),
        "covs_invsym" => () -> rdrobust(S, :y, :x; covs = [:z1, :z2], covs_drop = :invsym),
        "weights" => () -> rdrobust(S, :y, :x; weights = :w),
        "weights_hc3" => () -> rdrobust(S, :y, :x; weights = :w, vce = :hc3),
        "deriv1" => () -> rdrobust(S, :y, :x; deriv = 1),
        "deriv1_covs" => () -> rdrobust(S, :y, :x; deriv = 1, covs = :z1),
        "fuzzy" => () -> rdrobust(S, :yf, :x; fuzzy = :t),
        "fuzzy_sharpbw" => () -> rdrobust(S, :yf, :x; fuzzy = :t, sharpbw = true),
        "fuzzy_covs" => () -> rdrobust(S, :yf, :x; fuzzy = :t, covs = [:z1, :z2]),
        "fuzzy_hc1" => () -> rdrobust(S, :yf, :x; fuzzy = :t, vce = :hc1),
        "fuzzy_cr1" => () -> rdrobust(S, :yf, :x; fuzzy = :t, vce = :cr1, cluster = :cl),
        "fuzzy_cr3" => () -> rdrobust(S, :yf, :x; fuzzy = :t, vce = :cr3, cluster = :cl),
        "fuzzy_deriv1" => () -> rdrobust(S, :yf, :x; fuzzy = :t, deriv = 1),
        "fuzzy_covs_cr2" => () -> rdrobust(S, :yf, :x; fuzzy = :t, covs = [:z1, :z2], vce = :cr2, cluster = :cl),
        "fuzzy_all" => () -> rdrobust(S, :yf, :x; fuzzy = :t, all = true),
        "mass_adjust" => () -> rdrobust(S, :yd, :xd),
        "mass_check" => () -> rdrobust(S, :yd, :xd; masspoints = :check),
        "mass_off" => () -> rdrobust(S, :yd, :xd; masspoints = :off),
        "mass_hc1" => () -> rdrobust(S, :yd, :xd; vce = :hc1),
        "mass_off_hc1" => () -> rdrobust(S, :yd, :xd; masspoints = :off, vce = :hc1),
        "mass_cerrd" => () -> rdrobust(S, :yd, :xd; bwselect = :cerrd),
        "fuzzy_onesided" => () -> rdrobust(S1, :yf, :x; fuzzy = :t1),
        "deriv2" => () -> rdrobust(S, :y, :x; deriv = 2),
        "deriv2_covs" => () -> rdrobust(S, :y, :x; deriv = 2, covs = [:z1, :z2]),
        "covs_off" => () -> rdrobust(S, :y, :x; covs = [:z1, :z2, :z3], covs_drop = :off),
        "weights_cr1" => () -> rdrobust(S, :y, :x; weights = :w, vce = :cr1, cluster = :cl),
        "p3_uni_cr3" => () -> rdrobust(S, :y, :x; p = 3, kernel = :uni, vce = :cr3, cluster = :cl),
        "c02_mass" => () -> rdrobust(S, :yd, :xd; c = 0.2),
    )
    for bw in ("mserd", "msetwo", "msesum", "msecomb1", "msecomb2", "cerrd", "certwo", "cersum", "cercomb1", "cercomb2")
        d["bw_$bw"] = () -> rdrobust(S, :y, :x; bwselect = Symbol(bw))
    end
    for v in ("hc0", "hc1", "hc2", "hc3")
        d[v] = () -> rdrobust(S, :y, :x; vce = Symbol(v))
    end
    for v in ("cr1", "cr2", "cr3")
        d[v] = () -> rdrobust(S, :y, :x; vce = Symbol(v), cluster = :cl)
    end
    d
end

const RDBWSELECT_SPECS = let S = SAMPLE
    Dict{String,Function}(
        "bws_default" => () -> rdbwselect(S, :y, :x),
        "bws_all" => () -> rdbwselect(S, :y, :x; all = true),
        "bws_all_p2" => () -> rdbwselect(S, :y, :x; all = true, p = 2, kernel = :epa),
        "bws_covs" => () -> rdbwselect(S, :y, :x; covs = [:z1, :z2, :z3], all = true),
        "bws_fuzzy" => () -> rdbwselect(S, :yf, :x; fuzzy = :t, all = true),
        "bws_cr1" => () -> rdbwselect(S, :y, :x; vce = :cr1, cluster = :cl, all = true),
        "bws_hc3" => () -> rdbwselect(S, :y, :x; vce = :hc3, all = true),
        "bws_mass" => () -> rdbwselect(S, :yd, :xd; all = true),
        "bws_weights" => () -> rdbwselect(S, :y, :x; weights = :w, all = true),
        "bws_deriv1" => () -> rdbwselect(S, :y, :x; deriv = 1, all = true),
        "bws_onesided" => () -> rdbwselect(SAMPLE1, :yf, :x; fuzzy = :t1, all = true),
    )
end

const RDPLOT_SPECS = let S = SAMPLE
    d = Dict{String,Function}(
        "rdp_default" => () -> rdplot(S, :y, :x),
        "rdp_p2" => () -> rdplot(S, :y, :x; p = 2),
        "rdp_nbins" => () -> rdplot(S, :y, :x; nbins = 10),
        "rdp_nbins2" => () -> rdplot(S, :y, :x; nbins = (8, 12)),
        "rdp_scale" => () -> rdplot(S, :y, :x; scale = 2),
        "rdp_scale2" => () -> rdplot(S, :y, :x; scale = (0.5, 1.5), binselect = :qs),
        "rdp_h" => () -> rdplot(S, :y, :x; h = 0.5),
        "rdp_h2tri" => () -> rdplot(S, :y, :x; h = (0.4, 0.6), kernel = :triangular),
        "rdp_epa" => () -> rdplot(S, :y, :x; kernel = :epa, p = 1),
        "rdp_weights" => () -> rdplot(S, :y, :x; weights = :w),
        "rdp_covs" => () -> rdplot(S, :y, :x; covs = [:z1, :z2]),
        "rdp_covs_p1" => () -> rdplot(S, :y, :x; covs = :z1, p = 1, h = 0.4),
        "rdp_covs_zero" => () -> rdplot(S, :y, :x; covs = [:z1, :z2], covs_eval = :zero),
        "rdp_support" => () -> rdplot(S, :y, :x; support = (-1.5, 1.5)),
        "rdp_ci" => () -> rdplot(S, :y, :x; ci = 95),
        "rdp_ci90" => () -> rdplot(S, :y, :x; ci = 90, shade = true, binselect = :qsmv),
        "rdp_c02" => () -> rdplot(S, :y, :x; c = 0.2),
        "rdp_mass" => () -> rdplot(S, :yd, :xd),
        "rdp_mass_off" => () -> rdplot(S, :yd, :xd; masspoints = :off),
        "rdp_mass_qs" => () -> rdplot(S, :yd, :xd; binselect = :qs),
    )
    for b in ("es", "esmv", "espr", "esmvpr", "qs", "qsmv", "qspr", "qsmvpr")
        d["rdp_$b"] = () -> rdplot(S, :y, :x; binselect = Symbol(b))
    end
    d
end

# The rdrobust fields that carry an e() scalar of the same name.
const RD_SCALARS = (:N, :N_l, :N_r, :N_h_l, :N_h_r, :N_b_l, :N_b_r, :c, :p, :q, :h_l, :h_r, :b_l, :b_r,
                    :tau_cl, :tau_cl_l, :tau_cl_r, :tau_bc, :tau_bc_l, :tau_bc_r, :bias_l, :bias_r,
                    :se_tau_cl, :se_tau_rb, :level, :ci_l_cl, :ci_r_cl, :ci_l_rb, :ci_r_rb, :pv_cl, :pv_bc, :pv_rb,
                    :n_clust, :tau_T_cl, :tau_T_bc, :se_tau_T_cl, :se_tau_T_rb, :tau_T_cl_l, :tau_T_cl_r,
                    :tau_T_bc_l, :tau_T_bc_r)
const RD_MATRICES = (:beta_Y_p_l, :beta_Y_p_r, :beta_T_p_l, :beta_T_p_r, :coef_covs, :V_cl_l, :V_cl_r, :V_rb_l, :V_rb_r)

# Relative 1e-8 (the user's bar of 30 November 2026), with an absolute floor of 1e-8 times the
# spec's scale: an estimate near zero is compared in units of its standard error.
const RTOL = 1e-8
close_to(a, b, scale) = (isnan(a) && isnan(b)) || abs(a - b) <= RTOL * abs(b) + RTOL * scale

asmatrix(v::AbstractVector) = reshape(v, :, 1)
asmatrix(v::AbstractMatrix) = v

selected("rdrobust") && @testset "rdrobust against Stata" begin
    @test Set(keys(RDROBUST_SPECS)) == Set(k for k in keys(RDFIX) if !startswith(k, "bws_") && !startswith(k, "rdp_"))
    for (spec, f) in sort(collect(RDROBUST_SPECS); by = first)
        ref = RDFIX[spec]
        @test !haskey(ref, "_rc")
        m = quiet(f)
        scale = max(abs(ref["tau_cl"]), ref["se_tau_rb"])
        for s in RD_SCALARS
            haskey(ref, String(s)) || continue
            ok = close_to(Float64(getfield(m, s)), ref[String(s)], startswith(String(s), "pv") ? 1.0 : scale)
            ok || @info "rdrobust $spec: $s is $(getfield(m, s)), Stata $(ref[String(s)])"
            @test ok
        end
        for s in RD_MATRICES
            M = fixturematrix(ref, String(s))
            M === nothing && continue
            J = asmatrix(getfield(m, s))
            @test size(J) == size(M)
            ok = all(close_to.(J, M, maximum(abs, M)))
            ok || @info "rdrobust $spec: $s differs" J M
            @test ok
        end
        # e(b), e(V), e(ci) and e(bws) are the StatsAPI methods' and bws's.
        @test all(close_to.(coef(m), vec(fixturematrix(ref, "b")), scale))
        @test all(close_to.(vcov(m), fixturematrix(ref, "V"), scale^2))
        @test all(close_to.(confint(m), fixturematrix(ref, "ci"), scale))
        @test all(close_to.(bws(m), fixturematrix(ref, "bws"), 1.0))
    end
end

selected("rdbwselect") && @testset "rdbwselect against Stata" begin
    for (spec, f) in sort(collect(RDBWSELECT_SPECS); by = first)
        ref = RDFIX[spec]
        m = quiet(f)
        for (k, v) in ref
            startswith(k, "mat_") && continue
            ok = close_to(Float64(getproperty(m, Symbol(k))), v, 1.0)
            ok || @info "rdbwselect $spec: $k is $(getproperty(m, Symbol(k))), Stata $v"
            @test ok
        end
        @test all(close_to.(m.mat_h, vec(fixturematrix(ref, "mat_h")), 1.0))
        @test all(close_to.(m.mat_b, vec(fixturematrix(ref, "mat_b")), 1.0))
    end
end

# rdplot with Stata's float bin edges and fitted values (see src/rdrobust/plot.jl).
function stata_rdplot(f)
    D.STATA_FLOATS[] = true
    try
        return quiet(f)
    finally
        D.STATA_FLOATS[] = false
    end
end

selected("rdplot") && @testset "rdplot against Stata" begin
    @test Set(keys(RDPLOT_SPECS)) == Set(k for k in keys(RDFIX) if startswith(k, "rdp_"))
    for (spec, f) in sort(collect(RDPLOT_SPECS); by = first)
        ref = RDFIX[spec]
        m = stata_rdplot(f)
        for k in ("N", "N_l", "N_r", "N_h_l", "N_h_r", "c", "p", "J_star_l", "J_star_r")
            @test getfield(m, Symbol(k)) == ref[k]
        end
        @test all(close_to.(m.coef_l, vec(fixturematrix(ref, "coef_l")), maximum(abs, m.coef_l)))
        @test all(close_to.(m.coef_r, vec(fixturematrix(ref, "coef_r")), maximum(abs, m.coef_r)))
        haskey(ref, "coef_covs[1 1]") && @test all(close_to.(m.coef_covs, vec(fixturematrix(ref, "coef_covs")), 1.0))
        # Every bin Stata reports, and no other.
        ids = sort(unique([parse(Int, split(k[4:end], "_")[1]) for k in keys(ref) if startswith(k, "bin")]))
        @test m.bins.id == ids
        ok = true
        for (i, id) in enumerate(m.bins.id), col in (:N, :min_bin, :max_bin, :mean_bin, :mean_x, :mean_y, :se_y, :ci_l, :ci_r)
            ok &= close_to(Float64(getfield(m.bins, col)[i]), ref["bin$(id)_$col"], 1.0)
        end
        ok || @info "rdplot $spec: a bin differs"
        @test ok
    end
    # In double precision the quantile-spaced bins and the covariate-adjusted spreads move a
    # little; the numbers of bins and the polynomial do not.
    S = SAMPLE
    a = quiet(() -> rdplot(S, :y, :x; binselect = :qs))
    b = stata_rdplot(() -> rdplot(S, :y, :x; binselect = :qs))
    @test (a.J_star_l, a.J_star_r) == (b.J_star_l, b.J_star_r)
    @test a.coef_l == b.coef_l
    @test sum(a.bins.N) == a.N
    @test issorted(a.bins.min_bin) && all(a.bins.min_bin .< a.bins.max_bin)
end

selected("rdplot") && @testset "rdplot: rows and curve" begin
    S = SAMPLE
    m = rdplot(S, :y, :x)
    @test length(m.id) == length(S.x) && length(m.hat_y) == length(S.x)
    @test all(ismissing(m.id[i]) for i in eachindex(S.y) if ismissing(S.y[i]))
    @test count(!ismissing, m.id) == m.N
    i = findfirst(!ismissing, m.id)
    @test m.hat_y[i] ≈ sum((S.x[i] - m.c)^j * m.coef_r[j+1] for j in 0:m.p) || m.id[i] < 0
    @test length(m.curve.x) == 1000 && m.curve.x[500] == m.c
end

selected("rdrobust") && @testset "rdrobust: input" begin
    S = SAMPLE
    m = rdrobust(S, :y, :x)
    # Plain vectors give the same answer as the table, and missing values are dropped.
    keep = .!ismissing.(S.y)
    v = rdrobust(Float64.(S.y[keep]), Float64.(S.x[keep]))
    @test v.tau_cl == m.tau_cl && v.se_tau_rb == m.se_tau_rb && v.N == m.N
    @test m.N == count(keep)
    # Row order does not matter beyond rounding.
    perm = reverse(1:length(S.x))
    mp = rdrobust(map(c -> c[perm], S), :y, :x)
    @test mp.tau_cl ≈ m.tau_cl rtol = 1e-12
    @test mp.se_tau_rb ≈ m.se_tau_rb rtol = 1e-12
    # Covariates given as a matrix.
    rows = findall(i -> !ismissing(S.y[i]) && !ismissing(S.z1[i]), eachindex(S.y))
    Z = hcat(Float64.(S.z1[rows]), Float64.(S.z2[rows]))
    a = rdrobust(Float64.(S.y[rows]), Float64.(S.x[rows]); covs = Z)
    b = rdrobust(S, :y, :x; covs = [:z1, :z2])
    @test a.tau_cl ≈ b.tau_cl rtol = 1e-12
    # The input is never changed.
    y0 = copy(S.y)
    rdrobust(S, :y, :x; vce = :hc1)
    @test isequal(S.y, y0)
    # rdbwselect finds the bandwidths rdrobust uses.
    @test rdbwselect(S, :y, :x).h_mserd == m.h_l
    # A collinear covariate is dropped with a warning.
    Zc = merge(S, (; z4 = [ismissing(z) ? missing : 2z for z in S.z1]))
    @test_logs (:warn, r"Multicollinearity") match_mode = :any rdrobust(Zc, :y, :x; covs = [:z1, :z4])
end

selected("rdrobust") && @testset "rdrobust: errors" begin
    S = SAMPLE
    @test_throws DiscontinuityError rdrobust(S, :y, :x; c = 2)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; p = 2, q = 2)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; deriv = 2, p = 1)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; kernel = :gaussian)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; bwselect = :ik)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; vce = :cr1)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; level = 100)
    @test_throws DiscontinuityError rdrobust(S, :y, :nosuchcolumn)
    @test_throws DiscontinuityError rdrobust(S, :y, :x; masspoints = :sometimes)
    @test_throws DiscontinuityError rdbwselect(S, :y, :x; bwselect = :nosuch)
    @test_throws DiscontinuityError rdplot(S, :y, :x; binselect = :nosuch)
    # A fuzzy design whose first stage neither varies nor jumps is not identified.
    t0 = merge(S, (; t0 = zeros(length(S.x))))
    @test_throws DiscontinuityError rdrobust(t0, :y, :x; fuzzy = :t0)
end

selected("rdrobust") && @testset "rdrobust: printing" begin
    S = SAMPLE
    s = sprint(show, MIME"text/plain"(), rdrobust(S, :y, :x))
    @test occursin("Sharp RD estimates using local polynomial regression.", s)
    @test occursin("RD Effect", s) && occursin("Robust Inference", s)
    s = sprint(show, MIME"text/plain"(), quiet(() -> rdrobust(S, :yf, :x; fuzzy = :t, covs = [:z1], all = true)))
    @test occursin("Covariate-adjusted Fuzzy RD", s) && occursin("First-stage estimates", s) && occursin("Bias-corrected", s)
    @test occursin("cercomb2", sprint(show, MIME"text/plain"(), rdbwselect(S, :y, :x; all = true)))
    @test occursin("RD Plot with evenly spaced", sprint(show, MIME"text/plain"(), rdplot(S, :y, :x)))
    @test coeftable(rdrobust(S, :y, :x)) isa D.CoefTable
end

selected("rdrobust") && @testset "rdrobust: several outcomes" begin
    S = SAMPLE
    ys = [:y, :yd, :yf, :z2]
    for kw in ((;), (; vce = :hc1, covs = [:z1]), (; h = 0.3, vce = :cr2, cluster = :cl))
        ms = quiet(() -> rdrobust(S, ys, :x; kw...))
        @test length(ms) == length(ys)
        for (m, y) in zip(ms, ys)
            one = quiet(() -> rdrobust(S, y, :x; kw...))
            @test m.depvar == String(y) && m.N == one.N
            @test m.tau_cl == one.tau_cl && m.se_tau_rb == one.se_tau_rb && m.h_l == one.h_l
        end
    end
    # :y has missing values of its own, so it is fitted on its own rows.
    @test quiet(() -> rdrobust(S, [:y, :z2], :x))[1].N == count(!ismissing, S.y)
    @test_throws DiscontinuityError rdrobust(S, [:y, :nosuchcolumn], :x)
end

using Random: Xoshiro, rand, randn

# One side of a design made from vectors, for the tests of the pieces of a fit.
function rdside(y, x; c = 0.0, cluster = nothing, right = true)
    names = (yname = "y", xname = "x", tname = "", znames = String[], clname = cluster === nothing ? "" : "cl", wname = "")
    inp = D.rdinput(y, x, nothing, nothing, cluster, nothing, names; covs_drop = :pinv, sortx = false, nn = false)
    des = D.RDDesign(inp, Float64(c))
    return right ? des.right : des.left
end

selected("rdrobust") && @testset "rdrobust: infinite values" begin
    # Stata cannot hold an infinity (log(0) is its missing value), so a row with one is dropped.
    S = SAMPLE
    keep = .!ismissing.(S.y)
    y = Float64.(S.y[keep]); x = Float64.(S.x[keep])
    m = rdrobust(y, x)
    mi = rdrobust(vcat(1.0, y, Inf, 2.0), vcat(-Inf, x, 0.1, Inf))
    @test (mi.N, mi.tau_cl, mi.se_tau_rb, mi.h_l) == (m.N, m.tau_cl, m.se_tau_rb, m.h_l)
    @test rdbwselect(vcat(1.0, y), vcat(Inf, x)).h_mserd == m.h_l
    p = rdplot(y, x); pinf = rdplot(vcat(1.0, y), vcat(-Inf, x))
    @test (pinf.N, pinf.J_star_l, pinf.J_star_r) == (p.N, p.J_star_l, p.J_star_r)
    @test ismissing(pinf.id[1])
    # In a covariate and in the weights too.
    z = Float64.(S.z2[keep]); w = Float64.(S.w[keep])
    zi = copy(z); zi[7] = Inf; wi = copy(w); wi[7] = Inf
    rest = setdiff(eachindex(y), 7)
    a = quiet(() -> rdrobust(y, x; covs = zi, weights = wi))
    b = quiet(() -> rdrobust(y[rest], x[rest]; covs = z[rest], weights = w[rest]))
    @test (a.N, a.tau_cl, a.se_tau_rb) == (b.N, b.tau_cl, b.se_tau_rb)
end

selected("rdrobust") && @testset "rdrobust: nearest neighbours at mass points" begin
    # Stata's rdrobust_res() with vce(nn), row by row.
    function rowbyrow(s, n, matches)
        res = zeros(n)
        for pos in 1:n
            rpos = Int(s.dups[pos] - s.dupsid[pos]); lpos = Int(s.dupsid[pos] - 1)
            while lpos + rpos < min(matches, n - 1)
                if pos - lpos - 1 <= 0
                    rpos += s.dups[pos+rpos+1]
                elseif pos + rpos + 1 > n
                    lpos += s.dups[pos-lpos-1]
                else
                    dl = s.a[pos] - s.a[pos-lpos-1]; dr = s.a[pos+rpos+1] - s.a[pos]
                    tol = max(dl, dr) * sqrt(eps(1.0))
                    dl - dr > tol ? (rpos += s.dups[pos+rpos+1]) : dr - dl > tol ? (lpos += s.dups[pos-lpos-1]) :
                    (rpos += s.dups[pos+rpos+1]; lpos += s.dups[pos-lpos-1])
                end
            end
            J = lpos + rpos
            t = 0.0
            for k in pos-lpos:pos+rpos
                t += s.D[1, k]
            end
            res[pos] = sqrt(J / (J + 1)) * (s.D[1, pos] - (t - s.D[1, pos]) / J)
        end
        return res
    end
    rng = Xoshiro(20261202)
    for (n, values) in ((400, 9), (400, 60), (1500, 25), (900, 0)), matches in (1, 3, 7), right in (true, false)
        x = values == 0 ? 2 .* rand(rng, n) .- 1 : rand(rng, -values:values, n) ./ values .+ 0.5 / values
        y = x .+ randn(rng, n)
        s = rdside(y, x; right)
        for window in (length(s), D.window(s, D.Triangular(), 0.5), D.window(s, D.Uniform(), 0.21))
            window > 1 || continue
            got = D.residuals(s, window, [1], D.NearestNeighbour(matches), nothing, nothing, nothing, 0)
            @test vec(got) == rowbyrow(s, window, matches)
        end
    end
    # A mass point of m rows costs m, not m²: with twelve values of x the residuals take about as
    # long as a fit's own residuals (they took several thousand times as long).
    n = 60_000
    x = rand(rng, -6:5, n) .+ 0.5; y = x .+ randn(rng, n)
    s = rdside(y, x)
    F = D.lpfit(D.moments(s, D.Uniform(), 10.0, 3, 1), 1, [1]; fallback = true)
    nn() = D.residuals(s, length(s), [1], D.NearestNeighbour(3), nothing, nothing, nothing, 0)
    hc() = D.residuals(s, length(s), [1], D.Heteroskedastic(0), F, F, D.Uniform(), 2)
    nn(); hc()
    @test minimum(@elapsed(nn()) for _ in 1:3) < 100 * minimum(@elapsed(hc()) for _ in 1:3)
end

selected("rdrobust") && @testset "rdrobust: CR2 and CR3 with many clusters" begin
    # The small symmetric eigen-solver against LAPACK's, on matrices of full rank, of rank one,
    # with equal eigenvalues and with none.
    rng = Xoshiro(20261203)
    for k in 1:6, kind in 1:5, _ in 1:6
        B = randn(rng, k, k)
        A = kind == 1 ? B + B' : kind == 2 ? B * B' : kind == 3 ? B[:, 1] * B[:, 1]' :
            kind == 4 ? Matrix(2.0I, k, k) : zeros(k, k)
        λ = zeros(k); V = zeros(k, k); W = copy(A)
        D.jacobi_eigen!(λ, V, W, k)
        scale = max(opnorm(A), 1e-300)
        @test maximum(abs, sort(λ) .- eigvals(Symmetric(A))) <= 1e-13 * scale
        @test maximum(abs, V' * V - I) <= 1e-13
        @test maximum(abs, V * Diagonal(λ) * V' - A) <= 1e-13 * scale
    end
    # Only the leading block is read, so one set of work arrays serves matrices of any order.
    A = [2.0 1.0 9.0; 1.0 3.0 9.0; 9.0 9.0 9.0]
    λ = zeros(3); V = zeros(3, 3)
    D.jacobi_eigen!(λ, V, copy(A), 2)
    @test sort(λ[1:2]) ≈ eigvals(Symmetric(A[1:2, 1:2]))
    # Nothing is allocated a cluster: beyond CR1's arrays, CR2 and CR3 need the sums by cluster
    # (under a kilobyte a cluster here; an eigen-decomposition by LAPACK took 45 or more).
    n, G = 15_000, 3_000
    x = 2 .* rand(rng, n) .- 1; cl = rand(rng, 1:G, n); y = x .+ randn(rng, n)
    bytes(vce) = (quiet(() -> rdrobust(y, x; vce, cluster = cl)); @allocated quiet(() -> rdrobust(y, x; vce, cluster = cl)))
    base = bytes(:cr1)
    @test bytes(:cr2) < base + 2_000 * G
    @test bytes(:cr3) < base + 2_000 * G
end

selected("rdplot") && @testset "rdplot: numbers of bins and the level of x" begin
    # The numbers of bins do not depend on the level or the units of the running variable. Stata's
    # do: it fits the polynomials behind them in powers of x itself, whose moment matrix is close to
    # singular away from zero. On this sample moved to 18 + x / 2, Stata 19 (rdplot 11.1.1) reports
    # the numbers below where the same data at zero give it those of the fixtures.
    S = SAMPLE
    selectors = (:es, :espr, :esmv, :esmvpr, :qs, :qspr, :qsmv, :qsmvpr)
    stata_moved = Dict(:es => (11, 9), :espr => (5, 6), :esmv => (52, 36), :esmvpr => (4, 8),
                       :qs => (11, 9), :qspr => (5, 6), :qsmv => (55, 36), :qsmvpr => (4, 9))
    bins(m) = (m.J_star_l, m.J_star_r)
    for b in selectors
        fixture = (Int(RDFIX["rdp_$b"]["J_star_l"]), Int(RDFIX["rdp_$b"]["J_star_r"]))
        @test bins(rdplot(S, :y, :x; binselect = b)) == fixture
        for (level, spread) in ((18.0, 0.5), (65.0, 5.0), (2000.0, 20.0), (1000.0, 1.0), (20000.0, 365.0), (0.0, 1e-6), (0.0, 1e6))
            moved = merge(S, (; x = level .+ spread .* S.x))
            @test bins(rdplot(moved, :y, :x; c = level, binselect = b)) == fixture
        end
        b in (:esmv, :qsmv) || @test stata_moved[b] != fixture
    end
    # With Stata's powers of x the order of the polynomial drops as in Stata: at 2000 + 20 x both
    # report (11, 8) for the selectors that mimic no variance, and at zero the switch changes nothing.
    D.STATA_RAW_POWERS[] = true
    try
        moved = merge(S, (; x = 2000.0 .+ 20.0 .* S.x))
        for b in (:es, :espr, :qs, :qspr)
            @test bins(rdplot(moved, :y, :x; c = 2000, binselect = b)) == (11, 8)
        end
        for b in selectors
            @test bins(rdplot(S, :y, :x; binselect = b)) == (Int(RDFIX["rdp_$b"]["J_star_l"]), Int(RDFIX["rdp_$b"]["J_star_r"]))
        end
    finally
        D.STATA_RAW_POWERS[] = false
    end
    # A running variable a thousand times its spread from zero used to fail outright.
    rng = Xoshiro(7)
    u = 2 .* rand(rng, 3000) .- 1
    y = 0.5 .+ 0.8 .* u .+ 0.4 .* (u .>= 0) .+ 0.3 .* randn(rng, 3000)
    @test bins(rdplot(y, u .+ 1000; c = 1000)) == bins(rdplot(y, u))
    # A scale that leaves a side without a bin is an error with a message.
    @test_throws DiscontinuityError rdplot(S, :y, :x; scale = 0.001)
    @test_throws DiscontinuityError rdplot(S, :y, :x; scale = (1, -1))
    @test_throws DiscontinuityError rdplot(S, :y, :x; scale = Inf)
end
