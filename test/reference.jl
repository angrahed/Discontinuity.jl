# The redesigned components against their first, line-by-line ports (test/reference/), on
# random designs the Stata fixtures do not cover: other sample sizes, cutoffs, ties, clusters,
# weights, covariates and fuzzy designs for rdrobust; other densities, jumps, heaping and
# orders for rddensity and lpdensity.

include(joinpath(@__DIR__, "reference", "RDReference.jl"))
include(joinpath(@__DIR__, "reference", "DensityReference.jl"))
const DR = DensityReference
using Random: Xoshiro, randn, rand

# A random design: n rows, running variable on (-1, 1) rounded to `digits` (ties when small).
function randomdesign(rng, n; digits = 6)
    x = round.(2 .* rand(rng, n) .- 1; digits)
    z1 = randn(rng, n); z2 = rand(rng, n)
    d = x .>= 0
    t = Float64.(rand(rng, n) .< 0.2 .+ 0.6 .* d)
    y = 0.3 .+ 0.7 .* x .- 0.4 .* x .^ 2 .+ 0.5 .* d .+ 0.2 .* z1 .+ 0.4 .* randn(rng, n)
    yf = 0.1 .+ 0.5 .* x .+ 0.8 .* t .+ 0.3 .* randn(rng, n)
    return (; x, y, yf, t, z1, z2, cl = rand(rng, 1:40, n), w = 0.5 .+ rand(rng, n))
end

const REF_FIELDS = (:h_l, :h_r, :b_l, :b_r, :tau_cl, :tau_bc, :se_tau_cl, :se_tau_rb, :bias_l, :bias_r,
                    :tau_T_cl, :tau_T_bc, :se_tau_T_cl, :se_tau_T_rb, :N_h_l, :N_h_r, :N_b_l, :N_b_r)

selected("reference") && @testset "rdrobust against the line-by-line port" begin
    rng = Xoshiro(20261130)
    nspec = 0
    for trial in 1:12
        n = rand(rng, (300, 800, 2500))
        T = randomdesign(rng, n; digits = trial % 3 == 0 ? 2 : 6)
        c = rand(rng, (0.0, 0.1, -0.2))
        cases = [(;), (; vce = :hc1), (; vce = :hc3, p = 2), (; vce = :cr1, cluster = :cl),
                 (; vce = :cr2, cluster = :cl, covs = [:z1]), (; vce = :cr3, cluster = :cl, weights = :w),
                 (; covs = [:z1, :z2], kernel = :epa), (; bwselect = :msetwo, kernel = :uniform),
                 (; bwselect = :cercomb2, deriv = 1), (; weights = :w, vce = :hc2, masspoints = :off),
                 (; h = 0.4, b = 0.6, vce = :hc0), (; nnmatch = 5, bwcheck = 25)]
        for kw in cases
            nspec += 1
            a = quiet(() -> rdrobust(T, :y, :x; c, kw...))
            b = quiet(() -> RDReference.rdrobust(T, :y, :x; c, kw...))
            scale = max(abs(b.tau_cl), b.se_tau_rb)
            for f in REF_FIELDS
                ok = close_to(Float64(getfield(a, f)), Float64(getfield(b, f)), scale)
                ok || @info "trial $trial $kw: $f is $(getfield(a, f)), the port's $(getfield(b, f))"
                @test ok
            end
            @test all(close_to.(a.V_rb_l, b.V_rb_l, maximum(abs, b.V_rb_l)))
        end
        for kw in [(;), (; covs = [:z1]), (; vce = :cr2, cluster = :cl), (; vce = :hc3, sharpbw = true)]
            nspec += 1
            a = quiet(() -> rdrobust(T, :yf, :x; c, fuzzy = :t, kw...))
            b = quiet(() -> RDReference.rdrobust(T, :yf, :x; c, fuzzy = :t, kw...))
            scale = max(abs(b.tau_cl), b.se_tau_rb)
            @test all(close_to(Float64(getfield(a, f)), Float64(getfield(b, f)), scale) for f in REF_FIELDS)
        end
        a = quiet(() -> rdbwselect(T, :y, :x; c, all = true))
        b = quiet(() -> RDReference.rdbwselect(T, :y, :x; c, all = true))
        @test all(close_to(a.h[s][i], b.h[s][i], 1.0) && close_to(a.b[s][i], b.b[s][i], 1.0)
                  for s in a.selectors for i in 1:2)
    end
    @test nspec == 12 * 16
end

include(joinpath(@__DIR__, "reference", "RDPlotReference.jl"))

# Whether two estimates agree: relative 1e-8, with an absolute floor of 1e-8 times `scale`.
same(a::Real, b::Real, scale = 1.0) = close_to(Float64(a), Float64(b), scale)
same(a::AbstractArray, b::AbstractArray, scale = 1.0) = size(a) == size(b) && all(same.(a, b, scale))


selected("reference") && @testset "rdplot against the port before its redesign" begin
    rng = Xoshiro(20261129)
    nspec = 0
    for trial in 1:10
        n = rand(rng, (300, 900, 3000))
        T = randomdesign(rng, n; digits = trial % 3 == 0 ? 2 : 6)
        c = rand(rng, (0.0, 0.1, -0.2))
        for kw in [(;), (; p = 2, binselect = :qs), (; nbins = (7, 11), kernel = :triangular, h = 0.5),
                   (; binselect = :espr, weights = :w), (; covs = [:z1, :z2], ci = 95), (; covs = :z1, covs_eval = :zero, p = 1),
                   (; binselect = :qsmvpr, scale = (0.5, 2.0)), (; kernel = :epanechnikov, h = (0.3, 0.6), support = (-1.5, 1.5)),
                   (; masspoints = :off, binselect = :esmv), (; p = 3, binselect = :qsmv, ci = 90)]
            nspec += 1
            a = quiet(() -> rdplot(T, :y, :x; c, kw...))
            b = quiet(() -> RDPlotReference.rdplot(T, :y, :x; c, kw...))
            @test (a.J_star_l, a.J_star_r, a.J_IMSE, a.J_MV, a.N_h_l, a.N_h_r, a.masspoints_found) ==
                  (b.J_star_l, b.J_star_r, b.J_IMSE, b.J_MV, b.N_h_l, b.N_h_r, b.masspoints_found)
            scale = maximum(abs, b.curve.y)
            @test same(a.coef_l .* 1.0, b.coef_l) && same(a.coef_r .* 1.0, b.coef_r) && same(a.coef_covs, b.coef_covs)
            @test same(a.curve.y, b.curve.y, scale) && isequal(a.id, b.id)
            @test all(same(getfield(a.bins, f), getfield(b.bins, f), scale) for f in (:mean_x, :mean_y, :se_y, :ci_l, :ci_r, :min_bin, :max_bin))
            @test all(same(coalesce(a.hat_y[i], NaN), coalesce(b.hat_y[i], NaN), scale) for i in eachindex(b.hat_y))
        end
    end
    @test nspec == 100
end

# A running variable with a density that jumps at the cutoff `c`, rounded to `digits` (heaped
# when small).
function randomdensity(rng, n, c; digits = 8)
    x = [rand(rng) < 0.55 ? c + abs(randn(rng)) * 0.6 : c - abs(randn(rng)) * 0.5 for _ in 1:n]
    return round.(x; digits)
end

const DENSITY_FIELDS = (:h_l, :h_r, :f_ql, :f_qr, :se_ql, :se_qr, :se_q, :f_pl, :f_pr, :se_pl, :se_pr, :se_p)

selected("reference") && @testset "rddensity against the line-by-line port" begin
    rng = Xoshiro(20261201)
    nspec = 0
    for trial in 1:8
        n = rand(rng, (400, 1200, 4000))
        c = rand(rng, (0.0, 0.25))
        x = randomdensity(rng, n, c; digits = trial % 3 == 0 ? 2 : 8)
        cases = [(;), (; p = 1), (; p = 3, kernel = :epanechnikov), (; p = 4, q = 5), (; kernel = :uniform, bwselect = :each),
                 (; fitselect = :restricted), (; fitselect = :restricted, p = 3, kernel = :uniform),
                 (; vce = :plugin), (; vce = :plugin, fitselect = :restricted, bwselect = :diff),
                 (; masspoints = false, bwselect = :sum), (; h = (0.3, 0.4)), (; regularize = false, p = 1),
                 (; bino_nstep = 5, bino_nw = 4), (; bino_w = 0.05, bino_wstep = (0.02, 0.03))]
        for kw in cases
            nspec += 1
            a = quiet(() -> rddensity(x; c, all = true, kw...))
            b = quiet(() -> DR.rddensity(x; c, all = true, kw...))
            for f in DENSITY_FIELDS
                ok = same(getfield(a, f), getfield(b, f), abs(getfield(b, f)))
                ok || @info "trial $trial $kw: $f is $(getfield(a, f)), the port's $(getfield(b, f))"
                @test ok
            end
            # Test statistics and p-values have a natural scale of one.
            @test same(a.T_q, b.T_q) && same(a.T_p, b.T_p) && same(a.pv_q, b.pv_q) && same(a.pv_p, b.pv_p)
            @test (a.N_h_l, a.N_h_r, a.masspoints_flag) == (b.N_h_l, b.N_h_r, b.masspoints_flag)
            @test a.binomial.N_l == b.binomial.N_l && a.binomial.N_r == b.binomial.N_r
            @test same(a.binomial.window_l, b.binomial.window_l) && same(a.binomial.pv, b.binomial.pv)
        end
        for kw in ((;), (; p = 3, fitselect = :restricted), (; vce = :plugin, kernel = :uniform), (; p = 5))
            nspec += 1
            a = rdbwdensity(x; c, kw...)
            b = DR.rdbwdensity(x; c, kw...)
            @test same(a.h, b.h, maximum(abs, filter(isfinite, b.h))) && same(a.BW_b, b.BW_b) && same(a.BW_c, b.BW_c)
        end

        # lpdensity and lpbwdensity, with weights.
        w = 0.5 .+ rand(rng, n)
        grid = collect(range(c - 0.8, c + 0.8; length = 9))
        for kw in [(; bw = 0.3), (; bw = 0.25, p = 1, q = 3, kernel = :epanechnikov), (; bw = 0.4, v = 0),
                   (; bw = 0.4, p = 3, v = 2, kernel = :uniform), (; bw = 0.3, q = 2), (; bw = 0.3, cweights = w, pweights = w),
                   (; bw = 0.35, pweights = w, masspoints = false), (; bwselect = :mse_dpi), (; bwselect = :imse_rot, p = 1),
                   (; bwselect = :imse_dpi, v = 0)]
            nspec += 1
            a = lpdensity(x; grid, kw...).result
            b = DR.lpdensity(x; grid, kw...).result
            @test same(a, b, maximum(abs, filter(isfinite, b)))
        end
        for kw in [(;), (; bwselect = :mse_rot), (; v = 2, p = 3), (; pweights = w), (; stdvar = false, kernel = :uniform)]
            nspec += 1
            @test same(lpbwdensity(x; grid, kw...).result, DR.lpbwdensity(x; grid, kw...).result)
        end

        # The plot.
        a = quiet(() -> rddensity(x; c))
        b = quiet(() -> DR.rddensity(x; c))
        for kw in [(;), (; plot_grid = :qs, plot_n = (7, 12)), (; plot_bwselect = :mse_dpi), (; hist_width = 0.1)]
            nspec += 1
            pa, pb = rdplotdensity(a; kw...), DR.rdplotdensity(b; kw...)
            @test all(same(getfield(pa, f), getfield(pb, f), maximum(abs, getfield(pb, f))) for f in (:grid, :bw, :f, :cil, :cir))
            # The bins follow the bandwidths, which agree to rounding.
            @test same(pa.hist.height, pb.hist.height, maximum(pb.hist.height)) && same(pa.hist.endl, pb.hist.endl, 1.0)
        end
    end
    @test nspec == 8 * (14 + 4 + 10 + 5 + 4)
end

include(joinpath(@__DIR__, "reference", "BinsregReference.jl"))
const BRef = BinsregReference

# A binscatter sample: y on x with two controls, weights, clusters and three groups; x rounded
# to `digits` (mass points when small).
function randombins(rng, n; digits = 6)
    x = round.(0.8 .* randn(rng, n) .+ 0.3 .* rand(rng, n); digits)
    w1, w2 = randn(rng, n), rand(rng, n)
    y = sin.(2 .* x) .+ 0.4 .* w1 .+ 0.5 .* randn(rng, n)
    return (; x, y, w1, w2, wt = 0.5 .+ rand(rng, n), fw = Float64.(rand(rng, 1:3, n)),
            cl = rand(rng, 1:50, n), g = rand(rng, 1:3, n))
end

# Two plot tables (named tuples of vectors, or nothing) agree.
function sametable(a, b)
    (a === nothing || b === nothing) && return a === b
    keys(a) == keys(b) || return false
    for k in keys(a)
        u, v = a[k], b[k]
        eltype(v) <: Real || (u == v || return false; continue)
        scale = maximum(abs, filter(isfinite, Float64.(v)); init = 1.0)
        same(Float64.(u), Float64.(v), scale) || return false
    end
    return true
end

maybe(v) = ismissing(v) ? NaN : Float64(v)

# The port takes binstest's test values as vectors only (a number fails there).
portable(kw) = (; (k => (k in (:testshapel, :testshaper, :testshape2) && v isa Real ? [Float64(v)] : v) for (k, v) in pairs(kw))...)

selected("reference") && @testset "binsreg against the line-by-line port" begin
    rng = Xoshiro(20261130)
    nspec = 0
    for trial in 1:6
        n = rand(rng, (600, 1500, 4000))
        T = randombins(rng, n; digits = trial % 3 == 0 ? 1 : 6)
        cases = [(;), (; line = true, ci = true, cb = true),
                 (; dots = (1, 1), line = (2, 2), ci = (3, 3), cb = (3, 3), nbins = 15),
                 (; w = [:w1, :w2], at = :median, ci = true, vce = :hc2),
                 (; weights = :wt, line = true, cb = true, binsmethod = :rot),
                 (; weights = :fw, weighttype = :fweight, ci = (2, 2), vce = :hc3),
                 (; weights = :wt, weighttype = :pweight, vce = :cluster, cluster = :cl, ci = true),
                 (; by = :g, line = true, ci = true), (; by = :g, samebinsby = true, cb = true),
                 (; deriv = 1, dots = (2, 2), line = (2, 2), ci = (3, 3)),
                 (; binspos = :es, nbins = 10, polyreg = 3, polyregcigrid = 5, w = [:w1]),
                 (; pselect = 0:2, nbins = 12, line = true), (; dotsgrid = (:mean, 3), cigrid = 4, ci = (1, 1), nbins = 8),
                 (; masspoints = :off, line = true, vce = :ols)]
        for kw in cases
            nspec += 1
            a = quiet(() -> binsreg(T, :y, :x; nsims = 300, rng = Xoshiro(trial), kw...))
            b = quiet(() -> BRef.binsreg(T, :y, :x; nsims = 300, rng = Xoshiro(trial), kw...))
            ok = a.nbins_by == b.nbins_by && same(a.cval_by, b.cval_by, 1.0) &&
                 all(same(maybe.(getfield(a, f)), maybe.(getfield(b, f)), 1.0) for f in (:imse_var_rot, :imse_bsq_rot, :imse_var_dpi, :imse_bsq_dpi)) &&
                 all(sametable(getfield(a, f), getfield(b, f)) for f in (:dots, :line, :ci, :cb, :poly, :polyci, :bins))
            ok || @info "binsreg trial $trial $kw differs from the port"
            @test ok
        end
        for kw in [(;), (; binsmethod = :rot), (; binspos = :es), (; bins = (2, 1)), (; deriv = 1, bins = (2, 2)),
                   (; nbins = 10, pselect = 0:3), (; w = [:w1, :w2], vce = :cluster, cluster = :cl),
                   (; weights = :wt), (; masspoints = :noadjust, vce = :hc3)]
            nspec += 1
            a = quiet(() -> binsregselect(T, :y, :x; kw...))
            b = quiet(() -> BRef.binsregselect(T, :y, :x; kw...))
            @test all(isequal(getfield(a, f), getfield(b, f)) for f in (:nbinsrot_poly, :nbinsrot_regul, :nbinsrot_uknot, :nbinsdpi, :nbinsdpi_uknot, :pdpi, :sdpi))
            @test all(same(getfield(a, f), getfield(b, f), 1.0) for f in (:imse_bsq_rot, :imse_var_rot, :imse_bsq_dpi, :imse_var_dpi)) && same(a.knot, b.knot)
        end
        for kw in [(; testshapel = 0, testshaper = [-1.0, 0.0], testshape2 = 0, testmodelpoly = 1, nbins = 10),
                   (; testshape2 = 0.5, lp = 2.0, testmodelpoly = 2, w = [:w1], vce = :cluster, cluster = :cl),
                   (; deriv = 1, testshapel = 1, bins = (2, 2))]
            nspec += 1
            a = quiet(() -> binstest(T, :y, :x; nsims = 300, rng = Xoshiro(trial), kw...))
            b = quiet(() -> BRef.binstest(T, :y, :x; nsims = 300, rng = Xoshiro(trial), portable(kw)...))
            @test a.nbins == b.nbins
            for f in (:stat_shapeL, :stat_shapeR, :stat_shape2, :stat_poly, :stat_model)
                @test same(getfield(a, f), getfield(b, f), 1.0)
            end
            # p-values count draws beyond the statistic: a draw within rounding of it may fall either side.
            for f in (:pval_shapeL, :pval_shapeR, :pval_shape2, :pval_poly, :pval_model)
                @test all(abs.(getfield(a, f) .- getfield(b, f)) .<= 1 / 300 + 1e-12 .|| isnan.(getfield(b, f)))
            end
        end
        for kw in [(; by = :g), (; by = :g, w = [:w1, :w2], bynbins = 8, pwc = (2, 2)), (; by = :g, testtype = :l), (; by = :g, lp = 2.0)]
            nspec += 1
            a = quiet(() -> binspwc(T, :y, :x; nsims = 300, rng = Xoshiro(trial), kw...))
            b = quiet(() -> BRef.binspwc(T, :y, :x; nsims = 300, rng = Xoshiro(trial), kw...))
            @test a.nbins_by == b.nbins_by && same(a.stat, b.stat, 1.0) && same(a.tstat, b.tstat, 1.0)
            @test all(abs.(a.pval .- b.pval) .<= 1 / 300 + 1e-12)
        end
    end
    @test nspec == 6 * (14 + 9 + 3 + 4)
end
