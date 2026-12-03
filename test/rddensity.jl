# Tests of rddensity, rdbwdensity, rdplotdensity, lpdensity and lpbwdensity against Stata's
# numbers in test/fixtures/rddensity.csv (written by test/stata/rddensity.do).
#
# Everything Stata computes deterministically is compared to a relative 1e-9, with three
# exceptions.
#
# - Where Stata loses precision in rddensity_fv (high orders, or tiny windows; see
#   src/rddensity/fv.jl and tailsums in src/rddensity/mata.jl), Julia is compared to 1e-9 with
#   the same computation in 256-bit arithmetic, and to Stata as closely as Stata's own error
#   allows; at p = 7 Stata's numbers are wrong in the first digit and the test says so.
# - The bandwidths lpbwdensity chooses (and rddensity's plot with plot_bwselect). Stata's
#   optimize() stops when g inv(H) g' < 1e-5, an absolute bound on a criterion of order 1e-4
#   (density, v = 1) or 1e-7 (distribution function, v = 0), so its bandwidth lies within 5e-4
#   of the minimum for v = 1 and within a few per cent for v = 0. The tests check that Julia's
#   bandwidth is the minimum of the criterion (lower than at Stata's) and close to Stata's, then
#   recompute everything else with Stata's bandwidths and compare it to 1e-9. With nostdvar,
#   Stata's dpi selectors are wrong: their preliminary rule-of-thumb calls standardise the
#   caller's data and grid in place (Mata passes arguments by reference), so the rest of the
#   selector runs on standardised data and returns a bandwidth in mixed units. Julia's choice
#   does not depend on the scale of the data, with or without stdvar; the tests check that.
# - Uniform confidence bands, whose critical value both simulate: that value is compared to 3
#   per cent, the rest to 1e-9.
#
# The testsets after the plot's cover what the fixtures do not reach: a skewed sample (Stata's
# numbers for it are in this file), fits the rows within the bandwidth do not determine, missing
# and non-finite input, and the work of lpbwdensity and of a uniform band.

const RDD = readfixture("rddensity.csv")
const RB = parentmodule(Discontinuity.var"@recipe")        # RecipesBase, which the tests do not load
# Plots.jl says which attributes it supports; without it, a recipe applied by hand needs this.
hasmethod(RB.is_key_supported, Tuple{Symbol}) || @eval RB.is_key_supported(::Symbol) = true
const Random = Discontinuity.Random
const Tables = Discontinuity.Tables
const RDD_JUMP = readtable(joinpath(FIXTURES, "rddensity_sample.csv"))

# The data of each running variable the do-file uses.
rdd_table(col::Symbol) = col in (:xj, :xh) ? RDD_JUMP : SAMPLE

# The largest relative difference from Stata, and the count of numbers compared, by kind.
const RDD_STATS = Dict{Symbol,Vector{Float64}}()

reldiff(a, b) = (isnan(a) && isnan(b)) || a == b ? 0.0 : abs(a - b) / max(abs(a), abs(b))

# Whether Julia's number a matches Stata's b, to a relative rtol or an absolute atol (for
# numbers that are zero up to rounding, such as a grid point at the cutoff).
function matches(a::Real, b::Real; rtol = 1e-9, atol = 1e-14, kind = :exact)
    d = reldiff(Float64(a), Float64(b))
    push!(get!(RDD_STATS, kind, Float64[]), abs(a - b) <= atol ? 0.0 : d)
    return d <= rtol || abs(a - b) <= atol
end

# The fixture's rows "name[i 1]" as a vector.
fixturevector(d, name) = (M = fixturematrix(d, name); M === nothing ? nothing : vec(M))

# rddensity: every e() scalar and the binomial tests.
function compare_rddensity(spec, r; rtol = 1e-9)
    d = RDD[spec]
    for (key, value) in d
        (occursin('[', key) || key == "_rc") && continue
        @test matches(getfield(r, Symbol(key)), value; rtol, kind = rtol > 1e-9 ? :imprecise : :exact)
    end
    wl = fixturevector(d, "bino_wl")
    @test (wl === nothing) == (r.binomial === nothing)
    if wl !== nothing
        b = r.binomial
        @test length(b.window_l) == length(wl)
        for (field, name) in ((:window_l, "bino_wl"), (:window_r, "bino_wr"), (:N_l, "bino_nl"),
                              (:N_r, "bino_nr"), (:pv, "bino_pv"))
            @test all(matches.(getfield(b, field), fixturevector(d, name)))
        end
    end
end

const RDD_SPECS = [
    "default" => (:x, (;)),
    "all" => (:x, (; all = true)),
    "p1" => (:x, (; p = 1, all = true)),
    "p3" => (:x, (; p = 3, all = true)),
    "q2" => (:x, (; p = 2, q = 2, all = true)),
    "epa" => (:x, (; kernel = :epanechnikov, all = true)),
    "uni" => (:x, (; kernel = :uniform, all = true)),
    "bw_each" => (:x, (; bwselect = :each, all = true)),
    "bw_diff" => (:x, (; bwselect = :diff, all = true)),
    "bw_sum" => (:x, (; bwselect = :sum, all = true)),
    "restricted" => (:x, (; fitselect = :restricted, all = true)),
    "restricted_diff" => (:x, (; fitselect = :restricted, bwselect = :diff)),
    "restricted_sum" => (:x, (; fitselect = :restricted, bwselect = :sum, kernel = :epanechnikov)),
    "plugin" => (:x, (; vce = :plugin, all = true)),
    "plugin_uni" => (:x, (; vce = :plugin, kernel = :uniform, all = true)),
    "plugin_epa_each" => (:x, (; vce = :plugin, kernel = :epanechnikov, bwselect = :each)),
    "plugin_restr" => (:x, (; vce = :plugin, fitselect = :restricted, all = true)),
    "plugin_restr_uni" => (:x, (; vce = :plugin, fitselect = :restricted, kernel = :uniform, p = 3)),
    "restricted_p1" => (:x, (; fitselect = :restricted, p = 1, all = true)),
    "c02" => (:x, (; c = 0.2, all = true)),
    "cm03" => (:x, (; c = -0.3, kernel = :uniform)),
    "h03" => (:x, (; h = 0.3, all = true)),
    "h0304" => (:x, (; h = (0.3, 0.4), all = true)),
    "h04_0" => (:x, (; h = (0.4, 0))),
    "h03_restricted" => (:x, (; h = 0.3, fitselect = :restricted)),
    "h2" => (:x, (; h = 2)),
    "noregularize" => (:x, (; regularize = false, all = true)),
    "nlocalmin0" => (:x, (; nlocalmin = 0, nuniquemin = 0)),
    "nlocalmin300" => (:x, (; nlocalmin = 300)),
    "nuniquemin300" => (:x, (; nuniquemin = 300, p = 1)),
    "nomasspoints" => (:x, (; masspoints = false)),
    "single" => (:x, (; precision = :single, all = true)),
    "single_c" => (:x, (; precision = :single, c = 0.1, h = 0.35)),
    "bino_n" => (:x, (; bino_n = 35)),
    "bino_nstep" => (:x, (; bino_nstep = 15)),
    "bino_n_nstep" => (:x, (; bino_n = 10, bino_nstep = 7, bino_nw = 12)),
    "bino_w" => (:x, (; bino_w = 0.05)),
    "bino_w2" => (:x, (; bino_w = (0.05, 0.08), bino_nw = 4)),
    "bino_wstep" => (:x, (; bino_wstep = 0.02)),
    "bino_w_wstep" => (:x, (; bino_w = (0.01, 0.02), bino_wstep = (0.02, 0.03), bino_nw = 6)),
    "bino_w_nstep" => (:x, (; bino_w = 0.04, bino_nstep = 20)),
    "bino_nw1" => (:x, (; bino_nw = 1)),
    "bino_nw3_h05" => (:x, (; bino_nw = 3, h = 0.5)),
    "bino_wide" => (:x, (; bino_n = 200)),
    "nobinomial" => (:x, (; binomial = false)),
    "bino_empty" => (:x, (; bino_w = 0.00001, bino_wstep = 0.00001, bino_nw = 3)),
    "bino_p095" => (:x, (; bino_p = 0.95, bino_n = 3, bino_nstep = 2, bino_nw = 5)),
    "bino_p01" => (:x, (; bino_p = 0.1, bino_w = 0.002, bino_wstep = 0.003, bino_nw = 5)),
    "bino_p04" => (:x, (; bino_p = 0.4)),
    "bino_p065" => (:x, (; bino_p = 0.65, bino_n = 60, bino_nw = 4)),
    "mass" => (:xd, (; all = true)),
    "mass_off" => (:xd, (; masspoints = false, all = true)),
    "mass_restricted" => (:xd, (; fitselect = :restricted, all = true)),
    "mass_plugin" => (:xd, (; vce = :plugin)),
    "mass_h" => (:xd, (; h = (0.3, 0.25), all = true)),
    "mass_p1_uni" => (:xd, (; p = 1, kernel = :uniform, bwselect = :each)),
    "mass_bino" => (:xd, (; bino_nstep = 10, bino_nw = 5)),
    "jump" => (:xj, (; c = 50, all = true)),
    "jump_restricted" => (:xj, (; c = 50, fitselect = :restricted, vce = :plugin, all = true)),
    "jump_h" => (:xj, (; c = 50, h = (8, 6), kernel = :epanechnikov, all = true)),
    "jump_heaped" => (:xh, (; c = 50, all = true)),
    "jump_heaped_off" => (:xh, (; c = 50, masspoints = false, p = 1)),
]

# Specifications where Stata's numbers lose precision, with the tolerance Stata's error allows
# (`nothing`: Stata's numbers are wrong). Stata's inverse of X'WX loses the digits at high
# orders, and its running sum through all the columns of X'W loses them in tiny windows, where
# the high powers are small.
const RDD_IMPRECISE = [
    "p4q6" => (:x, (; p = 4, q = 6, all = true), 1e-5),
    "p7" => (:x, (; p = 7, all = true), nothing),
    "h003" => (:x, (; h = 0.03), 1e-8),
    "mass_noreg" => (:xd, (; regularize = false, h = (0, 0.5)), 1e-8),
    "plugin_q5" => (:x, (; vce = :plugin, p = 2, q = 5, all = true), 1e-8),
]

# rddensity's estimation in 256-bit arithmetic, with the defaults of rddensity.
function exact_test(x; p = 2, q = p + 1, h = 0, all = false, regularize = true, vce = :jackknife)
    hl, hr = h isa Tuple ? h : (h, h)
    setprecision(BigFloat, 256) do
        DR.density_test(BigFloat.(x), 0.0, p, q, :triangular, :unrestricted, vce, Float64(hl),
                       Float64(hr), :comb, all, true, regularize, 20 + p + 1, 20 + p + 1, :double)
    end
end

const RDD_ERRORS = [
    "err_c" => (; c = 1.5), "err_p" => (; p = 8), "err_pq" => (; p = 3, q = 2), "err_h" => (; h = -0.2),
    "err_restricted_h" => (; fitselect = :restricted, h = (0.3, 0.4)),
    "err_restricted_each" => (; fitselect = :restricted, bwselect = :each),
    "err_kernel" => (; kernel = :gaussian), "err_vce" => (; vce = :hc0), "err_bino_p" => (; bino_p = 1.2),
    "err_small_h" => (; h = 0.005), "err_nobs" => (; c = -0.995),
]

const RDBW_SPECS = [
    "bw_default" => (:x, (;)),
    "bw_p1" => (:x, (; p = 1)),
    "bw_p3_epa" => (:x, (; p = 3, kernel = :epanechnikov)),
    "bw_restricted" => (:x, (; fitselect = :restricted)),
    "bw_restricted_p3" => (:x, (; fitselect = :restricted, p = 3, kernel = :uniform)),
    "bw_restricted_p1" => (:x, (; fitselect = :restricted, p = 1)),
    "bw_plugin" => (:x, (; vce = :plugin)),
    "bw_plugin_restr" => (:x, (; vce = :plugin, fitselect = :restricted)),
    "bw_c" => (:x, (; c = 0.25)),
    "bw_noreg" => (:x, (; regularize = false, p = 1)),
    "bw_nlocalmin" => (:x, (; nlocalmin = 600, nuniquemin = 0)),
    "bw_single" => (:x, (; precision = :single)),
    "bw_mass" => (:xd, (;)),
    "bw_mass_off" => (:xd, (; masspoints = false)),
    "bw_mass_noreg" => (:xd, (; regularize = false)),
    "bw_mass_restr_plug" => (:xd, (; fitselect = :restricted, vce = :plugin, kernel = :epanechnikov)),
    "bw_jump" => (:xj, (; c = 50)),
    "bw_jump_heaped" => (:xh, (; c = 50, p = 3)),
]

# lpdensity with given bandwidths; the grid is Stata's (`nothing`: the default grid).
const LP_SPECS = [
    "lp_bw03" => (:x, (; bw = 0.3)),
    "lp_q2" => (:x, (; bw = 0.3, q = 2)),
    "lp_p1_epa" => (:x, (; bw = 0.25, p = 1, kernel = :epanechnikov)),
    "lp_v0" => (:x, (; bw = 0.3, v = 0)),
    "lp_v2" => (:x, (; bw = 0.4, p = 3, v = 2)),
    "lp_uni_scale" => (:x, (; bw = 0.3, kernel = :uniform, scale = 0.5, level = 90)),
    "lp_weights" => (:x, (; bw = 0.3, cweights = :w, pweights = :w)),
    "lp_cweights" => (:x, (; bw = 0.3, cweights = :w)),
    "lp_mass" => (:xd, (; bw = 0.3)),
    "lp_mass_off" => (:xd, (; bw = 0.3, masspoints = false)),
    "lp_mass_q2" => (:xd, (; bw = 0.35, q = 2, kernel = :epanechnikov)),
]

# lpbwdensity, with the agreement Stata's optimiser allows.
const LPBW_SPECS = [
    ["lpbw_$m" => (:x, (; bwselect = Symbol(m))) for m in ("mse-dpi", "imse-dpi", "mse-rot", "imse-rot")];
    ["lpbw_mass_$m" => (:xd, (; bwselect = Symbol(m))) for m in ("mse-dpi", "imse-dpi", "mse-rot", "imse-rot")];
    "lpbw_v2_p3" => (:x, (; v = 2, p = 3, kernel = :epanechnikov))
    "lpbw_v0_rot" => (:x, (; v = 0, bwselect = :mse_rot))
    "lpbw_v0_irot" => (:x, (; v = 0, bwselect = :imse_rot, kernel = :uniform))
    "lpbw_v0_imse" => (:x, (; v = 0, bwselect = :imse_dpi))
    "lpbw_uni" => (:x, (; kernel = :uniform, bwselect = :mse_rot))
    "lpbw_uni_dpi" => (:x, (; kernel = :uniform))
    "lpbw_epa_imse" => (:x, (; kernel = :epanechnikov, bwselect = :imse_dpi))
    "lpbw_noreg" => (:x, (; regularize = false, p = 1))
    "lpbw_weights" => (:x, (; pweights = :w))
    "lpbw_nomass" => (:xd, (; masspoints = false))
    "lpbw_defaultgrid" => (:x, (; grid = nothing))
]

# rddensity's plot: the options of rddensity, then those of rdplotdensity.
const PLOT_SPECS = [
    "plot" => (:x, (;), (;)),
    "plot_qs" => (:x, (;), (; plot_grid = :qs)),
    "plot_n" => (:x, (;), (; plot_n = (15, 8), plot_range = (-0.8, 0.9))),
    "plot_level" => (:x, (; kernel = :epanechnikov), (; level = 90)),
    "plot_q2" => (:x, (; p = 2, q = 2, h = 0.3), (;)),
    "plot_p1_uni" => (:x, (; p = 1, kernel = :uniform, bwselect = :each), (;)),
    "plot_hist_n" => (:x, (;), (; hist_n = (12, 9), hist_range = (-0.6, 0.5))),
    "plot_hist_width" => (:x, (;), (; hist_width = (0.05, 0.07))),
    "plot_hist_both" => (:x, (;), (; hist_n = 7, hist_width = 0.05)),
    "plot_hist_width1" => (:x, (;), (; hist_width = 0.04)),
    "plot_nohist" => (:x, (;), (; histogram = false)),
    "plot_wide" => (:x, (; h = (0.5, 0.45)), (;)),
    "plot_single" => (:x, (; precision = :single), (;)),
    "plot_mass" => (:xd, (;), (;)),
    "plot_mass_off" => (:xd, (; masspoints = false), (; plot_grid = :qs)),
    "plot_jump" => (:xj, (; c = 50), (;)),
    "plot_jump_heaped" => (:xh, (; c = 50), (; plot_grid = :qs, plot_n = 12)),
]

# Stata's lpdensity at its own bandwidths: the estimates of Julia's lpdensity with the grid and
# bandwidths taken from Stata's result, column by column, except the critical value of a
# uniform band, which is compared loosely.
function compare_lpresult(R, S; uniform = false)
    @test size(R) == size(S)
    for j in 1:10
        (uniform && j in (8, 9)) && continue
        @test all(matches.(R[:, j], S[:, j]))
    end
    if uniform
        est, se = all(isnan, S[:, 5]) ? (4, 6) : (5, 7)
        crit(M) = (M[1, 9] - M[1, est]) / M[1, se]
        @test matches(crit(R), crit(S); rtol = 0.03, kind = :simulated)
    end
end

# A selected bandwidth agrees with Stata's to the precision of Stata's optimiser (see the top).
compare_selected(h, s; rtol = 5e-4) = @test all(matches.(h, s; rtol, kind = :optimised))

selected("rddensity") && @testset "rddensity against Stata" begin
    for (spec, (col, kw)) in RDD_SPECS
        @testset "$spec" begin
            r = quiet(() -> rddensity(rdd_table(col), col; kw...))
            compare_rddensity(spec, r)
        end
    end
    for (spec, kw) in RDD_ERRORS
        @test haskey(RDD[spec], "_rc")
        @test_throws DiscontinuityError quiet(() -> rddensity(SAMPLE, :x; kw...))
    end
end

selected("rddensity") && @testset "rddensity where Stata loses precision" begin
    for (spec, (col, kw, rtol)) in RDD_IMPRECISE
        @testset "$spec" begin
            r = quiet(() -> rddensity(rdd_table(col), col; kw...))
            t = exact_test(Float64.(rdd_table(col)[col]); kw...)
            for (side, f) in (("q", t.fq), ("p", t.fp)), (field, key) in ((:f_l, "f_$(side)l"), (:f_r, "f_$(side)r"),
                    (:se_l, "se_$(side)l"), (:se_r, "se_$(side)r"), (:se, "se_$side"), (:T, "T_$side"), (:pv, "pv_$side"))
                haskey(RDD[spec], key) || continue
                @test matches(getfield(r, Symbol(key)), f[field]; kind = :exact256)
            end
            @test matches(r.h_l, t.hl; kind = :exact256) && matches(r.h_r, t.hr; kind = :exact256)
            if rtol === nothing
                # Stata's bandwidths and test are wrong in the first digit.
                @test reldiff(RDD[spec]["h_l"], t.hl) > 0.1 && reldiff(RDD[spec]["T_q"], t.fq.T) > 0.1
            else
                compare_rddensity(spec, r; rtol)
            end
        end
    end
end

# In the restricted model with p = 1 the bias of the sum of the densities is zero in exact
# arithmetic. With the Epanechnikov kernel Stata computes it as exactly 0, divides by it to a
# missing value and gives the sum the narrowest bandwidth the regularisation allows (22
# observations on each side); with the other kernels the rounding residue of 1e-34 gives it the
# widest, the range of the data, which is what a zero bias implies and what Julia gives in both
# cases. The restricted model's test then uses the bandwidth of the difference, and matches
# Stata's test run at that bandwidth.
selected("rddensity") && @testset "rddensity where Stata divides by a zero bias" begin
    r = quiet(() -> rddensity(SAMPLE, :x; vce = :plugin, fitselect = :restricted, kernel = :epanechnikov, p = 1, all = true))
    compare_rddensity("plugin_restr_epa_hdiff", r)
    @test RDD["plugin_restr_epa"]["h_l"] < r.h_l / 5
    b = rdbwdensity(SAMPLE, :x; fitselect = :restricted, p = 1, kernel = :epanechnikov)
    S = fixturematrix(RDD["bw_restricted_p1_epa"], "h")
    @test all(matches.(b.h[1:3, :], S[1:3, :])) && all(matches.(b.h[4, 2:3], S[4, 2:3]))
    @test b.h[4, 1] == maximum(abs, SAMPLE.x)
    @test S[4, 1] == max(sort(abs.(filter(<(0), SAMPLE.x)))[22], sort(filter(>=(0), SAMPLE.x))[22])
end

selected("rddensity rdbwdensity") && @testset "rddensity rdbwdensity against Stata" begin
    for (spec, (col, kw)) in RDBW_SPECS
        @testset "$spec" begin
            r = rdbwdensity(rdd_table(col), col; kw...)
            d = RDD[spec]
            @test all(matches.(r.h, fixturematrix(d, "h")))
            for key in ("c", "p", "N_l", "N_r", "BW_b", "BW_c")
                @test matches(getfield(r, Symbol(key)), d[key])
            end
        end
    end
    # At p = 5 the bias comes from a fit of order 7, whose inverse loses Stata seven digits:
    # Julia matches the 256-bit computation to 1e-9, Stata to 1e-5.
    r = rdbwdensity(SAMPLE, :x; p = 5, kernel = :uniform)
    exact = setprecision(BigFloat, 256) do
        DR.bwdensity(BigFloat.(SAMPLE.x), 0.0, 5, :uniform, :unrestricted, :jackknife, true, 26, 26, true, :double, "x").h
    end
    @test all(matches.(r.h, exact; kind = :exact256))
    @test all(matches.(r.h, fixturematrix(RDD["bw_p5_uni"], "h"); rtol = 1e-5, kind = :imprecise))
end

selected("rddensity lpdensity") && @testset "rddensity lpdensity against Stata" begin
    for (spec, (col, kw)) in LP_SPECS
        @testset "$spec" begin
            S = fixturematrix(RDD[spec], "result")
            r = lpdensity(rdd_table(col), col; grid = S[:, 1], kw...)
            compare_lpresult(r.result, S)
            @test (r.N, r.p, r.q, r.v) == Tuple(Int(RDD[spec][k]) for k in ("N", "p", "q", "v"))
        end
    end
    # The default grid, the 19 quantiles.
    S = fixturematrix(RDD["lp_defaultgrid"], "result")
    compare_lpresult(lpdensity(SAMPLE, :x; bw = 0.3).result, S)
    # A uniform band: Stata's and Julia's simulated critical values agree to 3 per cent.
    for (spec, q) in (("lp_ciuniform", 3), ("lp_ciuniform_q2", 2))
        S = fixturematrix(RDD[spec], "result")
        r = lpdensity(SAMPLE, :x; grid = S[:, 1], bw = 0.3, q, ciuniform = true, cisimul = 5000,
                      rng = Random.Xoshiro(1))
        compare_lpresult(r.result, S; uniform = true)
    end
    # With each bandwidth selector: the bandwidths to Stata's optimiser, the rest to 1e-9 with
    # Stata's bandwidths.
    for m in ("mse-dpi", "imse-dpi", "mse-rot", "imse-rot")
        S = fixturematrix(RDD["lp_$m"], "result")
        compare_selected(lpdensity(SAMPLE, :x; grid = S[:, 1], bwselect = Symbol(m)).result[:, 2], S[:, 2])
        compare_lpresult(lpdensity(SAMPLE, :x; grid = S[:, 1], bw = S[:, 2]).result, S)
    end
end

selected("rddensity lpbwdensity") && @testset "rddensity lpbwdensity against Stata" begin
    for (spec, (col, kw)) in LPBW_SPECS
        @testset "$spec" begin
            S = fixturematrix(RDD[spec], "result")
            x = collect(skipmissing(rdd_table(col)[col]))
            grid = haskey(kw, :grid) ? nothing : S[:, 1]
            r = lpbwdensity(rdd_table(col), col; grid, (k => v for (k, v) in pairs(kw) if k != :grid)...)
            @test all(matches.(r.result[:, 1], S[:, 1]))
            compare_selected(r.result[:, 2], S[:, 2]; rtol = get(kw, :v, 1) == 0 ? 5e-2 : 5e-4)
            # The effective sample sizes at Stata's bandwidths.
            @test r.result[:, 4] == S[:, 4]
            @test [count(v -> abs(v - S[j, 1]) <= S[j, 2], x) for j in axes(S, 1)] == S[:, 3]
        end
    end
    # Julia's bandwidth is the minimum of the criterion: lower than at Stata's bandwidth, which
    # stops within 1e-6 of the minimum's criterion for the density and 1e-2 for the distribution
    # function (v = 0), where Stata's bandwidth can be 3 per cent away.
    x = Float64.(SAMPLE.x)
    o = ones(length(x))
    for (spec, v, m, rtol, closeness) in (("lpbw_mse-dpi", 1, "mse-dpi", 5e-4, 1e-6),
                                          ("lpbw_mse-rot", 1, "mse-rot", 5e-4, 1e-6),
                                          ("lpbw_v0", 0, "mse-dpi", 5e-2, 1e-2),
                                          ("lpbw_v0_rot", 0, "mse-rot", 5e-2, 1e-2))
        S = fixturematrix(RDD[spec], "result")
        r = lpbwdensity(x; grid = S[:, 1], v, bwselect = Symbol(m))
        compare_selected(r.result[:, 2], S[:, 2]; rtol)
        data, grid, cw, pw, du, fu, iu, scale = DR.lp_prepare(x, S[:, 1], o, o, true)
        A, B, C = m == "mse-rot" ? DR.rot_terms(data, grid, 2, v, :triangular, cw, pw) :
                  DR.dpi_terms(data, grid, 2, v, :triangular, cw, pw, true, du, fu, iu)
        for j in axes(S, 1)
            crit(h) = DR.mse_criterion(h / scale, A[j:j], B[j:j], C[j:j], 2, v)
            @test crit(r.result[j, 2]) <= crit(S[j, 2]) * (1 + 1e-12)
            @test crit(S[j, 2]) <= crit(r.result[j, 2]) * (1 + closeness)
        end
    end
    # nostdvar: Julia's bandwidths do not depend on the scale; Stata's do (see the top).
    S = fixturematrix(RDD["lpbw_nostdvar"], "result")
    with, without = (lpbwdensity(x; grid = S[:, 1], stdvar).result[:, 2] for stdvar in (true, false))
    @test all(matches.(without, with; rtol = 1e-8))
    @test all(reldiff.(S[:, 2], fixturematrix(RDD["lpbw_mse-dpi"], "result")[:, 2]) .> 0.2)
    @test lpbwdensity(10 .* x .+ 3; grid = 10 .* S[:, 1] .+ 3, stdvar = false).result[:, 2] ≈ 10 .* with rtol = 1e-8
end

selected("rddensity plot") && @testset "rddensity plot against Stata" begin
    plotcolumns(d, pl, names) = for name in names
        S = fixturevector(d, "plot_$name")
        @test all(matches.(getfield(pl, Symbol(name)), S))
    end
    histcolumns(d, pl) = for name in ("width", "center", "height", "group", "endl", "endr")
        S = fixturevector(d, "plot_hist_$name")
        @test (S === nothing) == (pl.hist === nothing)
        S === nothing || @test all(matches.(pl.hist[Symbol(name)], S))
    end
    for (spec, (col, kw, plotkw)) in PLOT_SPECS
        @testset "$spec" begin
            r = quiet(() -> rddensity(rdd_table(col), col; kw...))
            compare_rddensity(spec, r)
            pl = rdplotdensity(r; plotkw...)
            plotcolumns(RDD[spec], pl, ("grid", "bw", "f", "cil", "cir", "group"))
            histcolumns(RDD[spec], pl)
        end
    end

    # Mata's rangen() ends exactly at its last argument. A grid of quantiles ends at the share
    # of observations up to the right end of the range, and the quantile of a level a rounding
    # error above it is the next observation: Stata's grid ends at 78.1591 here (rddensity 3.0,
    # 2 December 2026), and that of a rangen() that only adds steps at 78.2385.
    pl = rdplotdensity(quiet(() -> rddensity(RDD_JUMP, :xj; c = 50)); plot_grid = :qs, plot_n = (5, 7))
    stata = [20.053899999999999 10.201829058271739 .012810772109879773 .0060997114388550745 .020684843393573137
             28.617999999999999 10.201829058271739 .011554257987197836 .0089055010294074432 .012921246049461746
             35.972999999999999 10.201829058271739 .013534870150354875 .011559143906350699 .015875853408032655
             43.028799999999997 10.201829058271739 .013959247256506449 .01184197291370699 .01654640577491703
             50 10.201829058271739 .015393205285503623 .01294564302437275 .029404800186941211
             50 9.4047773491475475 .013961397387563043 .011385227656101926 .028271547393047991
             56.116 9.4047773491475475 .017758100444179383 .015528477354815454 .021310375819046726
             60.545099999999998 9.4047773491475475 .020360265356215379 .018254593400134529 .023882939693557911
             64.883899999999997 9.4047773491475475 .020921187638009767 .018455509986164808 .024244277023777853
             69.488399999999999 9.4047773491475475 .020882927735565774 .01726716535612631 .022812468894389155
             74.184799999999996 9.4047773491475475 .022289529948564035 .018984379535883677 .025086239582907514
             78.159099999999995 9.4047773491475475 .024813407199433583 .020273710168634374 .029199526595522]
    for (j, name) in enumerate((:grid, :bw, :f, :cil, :cir))
        @test all(matches.(getfield(pl, name), stata[:, j]))
    end

    # With plot_bwselect: the bandwidths to Stata's optimiser; the estimates with Stata's
    # bandwidths, from lpdensity on each side with the scale rddensity gives it.
    r = quiet(() -> rddensity(SAMPLE, :x))
    x = Float64.(SAMPLE.x)
    N = r.N_l + r.N_r
    sides = ((x[x .< 0], 1:10, Discontinuity.stata_macro(r.N_l / (N - 1))),
             (x[x .>= 0], 11:20, Discontinuity.stata_macro(r.N_r / (N - 1))))
    for m in ("mse-dpi", "imse-rot")
        d = RDD["plot_bw_$m"]
        pl = rdplotdensity(r; plot_bwselect = Symbol(m))
        plotcolumns(d, pl, ("grid", "group"))
        histcolumns(d, pl)
        compare_selected(pl.bw, fixturevector(d, "plot_bw"))
        for (data, rows, scale) in sides
            l = lpdensity(data; grid = fixturevector(d, "plot_grid")[rows], bw = fixturevector(d, "plot_bw")[rows],
                          scale = scale)
            for (j, name) in ((4, "f"), (8, "cil"), (9, "cir"))
                @test all(matches.(l.result[:, j], fixturevector(d, "plot_$name")[rows]))
            end
        end
    end

    # A uniform band: the estimates to 1e-9, the simulated critical value to 3 per cent.
    d = RDD["plot_ciuniform"]
    pl = rdplotdensity(r; plot_ciuniform = true, plot_cisimul = 5000, rng = Random.Xoshiro(2))
    plotcolumns(d, pl, ("grid", "bw", "f", "group"))
    for rows in (1:10, 11:20)
        width(cil, cir) = (cir[rows[1]] - cil[rows[1]])
        @test matches(width(pl.cil, pl.cir),
                      width(fixturevector(d, "plot_cil"), fixturevector(d, "plot_cir")); rtol = 0.03, kind = :simulated)
    end

    # The table and the recipe.
    pl = rdplotdensity(r)
    @test Tables.istable(pl)
    @test collect(Tables.columnnames(Tables.columns(pl))) == [:grid, :bw, :f, :cil, :cir, :group]
    series = RB.apply_recipe(Dict{Symbol,Any}(), pl)
    @test length(series) == 2 + 2 * 2 + 1           # bars, region and line on each side, cutoff
    @test length(RB.apply_recipe(Dict{Symbol,Any}(:citype => :all, :estype => :both), pl)) == 2 + 2 * 6 + 1
    @test RB.apply_recipe(Dict{Symbol,Any}(), r)[1].args[1] isa Discontinuity.RDDensityPlot
end

# Agreement with a reference that is not Stata (the line-by-line port, or an exact value), to the
# tolerance of `matches` and outside its counts.
agrees(a::Real, b::Real) = reldiff(Float64(a), Float64(b)) <= 1e-9 || abs(a - b) <= 1e-14

# A skewed running variable, made without random numbers: 2,000 values 40000 u^5 on an even grid
# of u, rounded (1,495 distinct values, the largest 39,950). Below a cutoff of 300 the data
# reach 300 from it and above it 39,650, and the preliminary bandwidth of the bias, set by the
# longer side, is 28,000: the left side's rows fill a hundredth of it. Stata's numbers (rddensity
# 3.0 on this sample, 2 December 2026) are the reference; the fits' basis has to span the rows
# and not the bandwidth to reach them (scaled by the bandwidth it gave h = 146 for Stata's 77).
skewed_sample() = [round(40000 * ((i - 0.5) / 2000)^5) for i in 1:2000]

const RDD_SKEWED = [
    300 => (; N_l = 751, N_r = 1249, N_h_l = 43, N_h_r = 36, h_l = 77.251102028272527, h_r = 77.251222530924679,
            f_ql = .0002393521610402, f_qr = .00026038299625569998, se_ql = .0001657665152572,
            se_qr = .0001411957877608, se_q = .00021774936983159999, T_q = .096582760408481003,
            pv_q = .92305774768205739, T_p = .092225229467057496),
    1000 => (; N_l = 956, N_r = 1044, N_h_l = 37, N_h_r = 32, h_l = 179.47121175532439, h_r = 179.4754880146838,
             f_ql = .000098145462182099995, f_qr = .000095892418871899998, se_ql = .000066034833042499997,
             se_qr = .000058254123701200001, se_q = .000088057606730999996, T_q = -.0255860157212668,
             pv_q = .97958754025756889, T_p = -.0072172621040048996),
]

selected("rddensity") && @testset "rddensity skewed running variables" begin
    x = skewed_sample()
    for (c, stata) in RDD_SKEWED
        r = quiet(() -> rddensity(x; c, all = true))
        for (key, value) in pairs(stata)
            @test matches(getfield(r, key), value)
        end
    end
    # A bandwidth far wider than the data, in every fit: the two models of rddensity and
    # lpdensity, against the line-by-line port, whose QR does not depend on the scale.
    x = Float64.(SAMPLE.x)
    for kw in ((; h = 50, q = 5), (; h = 50, q = 4, fitselect = :restricted), (; h = 1e6))
        r, port = quiet(() -> rddensity(x; all = true, kw...)), quiet(() -> DR.rddensity(x; all = true, kw...))
        @test all(agrees(getfield(r, f), getfield(port, f)) for f in (:f_ql, :f_qr, :se_q, :T_q, :T_p))
    end
    for kw in ((; bw = 1000.0), (; bw = 50.0, p = 3, v = 2), (; bw = 1000.0, kernel = :uniform))
        @test all(agrees.(lpdensity(x; kw...).result, DR.lpdensity(x; kw...).result))
    end
end

# Fits that the rows within the bandwidth do not determine. Stata's invsym() returns a
# generalised inverse there and numbers without meaning (on the integers 1 to 7 with a cutoff of
# 4, a density of zero on the left and a test statistic of 23); the package fails, and says
# what is short. The preliminary fits of the bandwidth selection report a side as not estimated
# instead, because the regularisation then sets the bandwidth, as in Stata.
selected("rddensity") && @testset "rddensity fits without a solution" begin
    message(f) = try
        quiet(f)
        ""
    catch e
        e isa DiscontinuityError ? e.msg : rethrow()
    end
    # Three values on a side, one at the edge of the bandwidth with no weight, for four
    # coefficients.
    x7 = Float64[v for v in 1:7 for _ in 1:(60 + 5v)]
    @test occursin("Not enough distinct values on the left", message(() -> rddensity(x7; c = 4)))
    @test occursin("needs 4", message(() -> rddensity(x7; c = 4)))
    @test occursin("restricted fit", message(() -> rddensity(x7; c = 4, fitselect = :restricted, h = 2)))
    @test occursin("Not enough distinct values on the right", message(() -> rddensity(x7; c = 4, h = (4, 2), p = 1, q = 2)))
    # Ten values: the test's fits are determined and match the port (which matched Stata on such
    # data); the bias fit of order 4 is not on the left, where there are four values.
    x10 = Float64[v for v in 1:10 for _ in 1:(40 + 7v + 25 * (v >= 5))]
    r, port = quiet(() -> rddensity(x10; c = 5, all = true)), quiet(() -> DR.rddensity(x10; c = 5, all = true))
    @test all(agrees(getfield(r, f), getfield(port, f)) for f in (:h_l, :h_r, :f_ql, :f_qr, :se_q, :T_q, :T_p))
    b = @test_logs (:warn, r"rdbwdensity: too few distinct values on the left") rdbwdensity(x10; c = 5)
    @test b.h[:, 1] == [4, 5, 5, 5] && isnan(b.h[1, 3]) && isfinite(b.h[2, 3])
    @test occursin("bandwidth could not be selected", message(() -> rddensity(x10; c = 5, regularize = false)))
    # A value at the edge of the bandwidth with a weight of 1e-14: three values for the three
    # coefficients of a quadratic, which then passes through them whatever the weights. The
    # Gram matrix cannot tell the value is there; the fit by rotations can.
    xe = Float64[v for v in -3:3 for _ in 1:(10 + v)]
    Y(v) = (count(<=(v), xe) - 1) / (length(xe) - 1)
    r = quiet(() -> rddensity(xe; h = 3 + 1e-13, p = 2, q = 2, binomial = false))
    @test agrees(r.f_ql, 1.5 * Y(-3) - 4 * Y(-2) + 2.5 * Y(-1))
    @test occursin("needs 3", message(() -> rddensity(xe; h = 3, p = 2, q = 2)))

    # lpdensity: a window without enough values is an error that names the grid point; the
    # selectors answer with the regularisation's bandwidth where their fits have too few.
    x = Float64.(SAMPLE.x)
    @test occursin("grid point 100.0", message(() -> lpdensity(x; grid = [0.0, 100.0], bw = 0.3)))
    x3 = Float64[1 + i % 3 for i in 1:900]
    @test all(h -> 0 < h < Inf, quiet(() -> lpbwdensity(x3)).result[:, 2])
    @test occursin("single value", message(() -> lpdensity(fill(1.0, 50))))
    # The plot's grid follows the range it is given: where it runs past the data the estimates
    # are NaN and a warning says so, and the rest are as before.
    r = quiet(() -> rddensity(x))
    pl = @test_logs (:warn, r"rdplotdensity: too few distinct values") rdplotdensity(r; plot_range = (-3, 0.9))
    @test all(isnan, pl.f[1:3]) && all(isfinite, pl.f[8:20]) && all(isfinite, pl.cil[8:20])
    # A histogram range with no observation on one side: Stata's Mata code stops on vectors of
    # different lengths.
    @test occursin("hist_range()", message(() -> rdplotdensity(r; hist_range = (-1e-9, 0.5))))
    @test occursin("hist_range()", message(() -> rdplotdensity(r; hist_range = (0.2, 0.5))))
end

# Missing and non-finite input: a row is dropped, as Stata drops a missing value; an option is
# an error that names it. No call returns NaN because of one bad value.
selected("rddensity") && @testset "rddensity non-finite input" begin
    x = Float64.(SAMPLE.x)
    w = Float64.(SAMPLE.w)
    xbad = Union{Missing,Float64}[x; Inf; -Inf; NaN; missing]
    wbad = [w; 1.0; 1.0; 1.0; 1.0]
    r = quiet(() -> rddensity(x))
    @test quiet(() -> rddensity(xbad)).T_q == r.T_q
    @test rdbwdensity(xbad).h == rdbwdensity(x).h
    @test lpdensity(xbad; bw = 0.3, pweights = wbad).result == lpdensity(x; bw = 0.3, pweights = w).result
    @test lpbwdensity(xbad; bwselect = :imse_rot).result == lpbwdensity(x; bwselect = :imse_rot).result
    rejects(f, option) = try
        quiet(f)
        false
    catch e
        e isa DiscontinuityError && occursin(option, e.msg)
    end
    for bad in (NaN, Inf, -Inf)
        @test rejects(() -> rddensity(x; c = bad), "c()")
        @test rejects(() -> rdbwdensity(x; c = bad), "c()")
        @test rejects(() -> rddensity(x; h = bad), "h()")
        @test rejects(() -> rddensity(x; h = (0.3, bad)), "h()")
        @test rejects(() -> rddensity(x; bino_w = bad), "bino_w()")
        @test rejects(() -> rddensity(x; bino_wstep = (0.1, bad)), "bino_wstep()")
        @test rejects(() -> rddensity(x; bino_p = bad), "bino_p()")
        @test rejects(() -> lpdensity(x; grid = [0.0, bad], bw = 0.3), "grid()")
        @test rejects(() -> lpbwdensity(x; grid = [0.0, bad]), "grid()")
        @test rejects(() -> lpdensity(x; bw = bad), "bw()")
        @test rejects(() -> lpdensity(x; grid = [0.0, 0.5], bw = [0.3, bad]), "bw()")
        @test rejects(() -> lpdensity(x; bw = 0.3, scale = bad), "scale()")
        @test rejects(() -> lpdensity(x; bw = 0.3, level = bad), "level()")
        @test rejects(() -> lpdensity(x; bw = 0.3, cweights = [bad; w[2:end]]), "cweights()")
        @test rejects(() -> lpbwdensity(x; pweights = [bad; w[2:end]]), "pweights()")
        @test rejects(() -> rdplotdensity(r; plot_range = (bad, 0.5)), "plot_range()")
        @test rejects(() -> rdplotdensity(r; hist_range = (-0.5, bad)), "hist_range()")
        @test rejects(() -> rdplotdensity(r; hist_width = bad), "hist_width()")
        @test rejects(() -> rdplotdensity(r; level = bad), "level()")
    end
    @test rejects(() -> lpdensity(x; grid = [0.0, missing], bw = 0.3), "grid()")
    @test rejects(() -> lpdensity(x; bw = 0), "bw()")
    @test rejects(() -> lpdensity(x; bw = 0.3, pweights = zeros(length(x))), "pweights()")
    @test rejects(() -> lpdensity(x; bw = 0.3, cweights = [isodd(i) ? 1.0 : -1.0 for i in eachindex(x)]), "cweights()")
end

# The work of lpbwdensity and of a uniform band. lpbwdensity's fits sum their rows without
# allocating for each (the two right-hand sides of the bias constants are one tuple, not two
# closures called through a tuple of them): what it allocates is a few arrays of the sample's
# length. A uniform band computes the covariances below the diagonal from the influences it
# kept, without allocating for a pair, and a grid point given twice is one estimate.
selected("rddensity lpdensity") && @testset "rddensity lpdensity work and uniform bands" begin
    n = 20_000
    spread = [2 * (i * 0.6180339887498949 % 1) - 1 for i in 1:n]              # over (-1, 1), unsorted
    lpbwdensity(spread)
    @test @allocated(lpbwdensity(spread)) < 400 * n                            # 214 n; 822 n with the closures
    grid80 = collect(range(-0.9, 0.9; length = 80))
    plain() = lpdensity(spread; grid = grid80, bw = 0.02)
    band() = lpdensity(spread; grid = grid80, bw = 0.02, ciuniform = true, cisimul = 10, rng = Random.Xoshiro(1))
    plain(); band()
    @test @allocated(band()) - @allocated(plain()) < 1_500_000                 # 0.75 MB; 3.2 MB with a vector a pair
    # The band against the port's, which builds the n-by-grid matrix of influences: the same
    # draws give the same critical value.
    x = Float64.(SAMPLE.x)
    for kw in ((; bw = 0.3), (; bw = 0.25, q = 2, kernel = :uniform), (; bw = 0.2, pweights = Float64.(SAMPLE.w), masspoints = false))
        a = lpdensity(x; grid = -0.8:0.1:0.8, ciuniform = true, cisimul = 300, rng = Random.Xoshiro(7), kw...)
        b = DR.lpdensity(x; grid = -0.8:0.1:0.8, ciuniform = true, cisimul = 300, rng = Random.Xoshiro(7), kw...)
        @test all(agrees.(a.result, b.result))
    end
    # A grid point given twice.
    once = lpdensity(x; grid = [0.0, 0.5], bw = 0.3, ciuniform = true, cisimul = 300, rng = Random.Xoshiro(1)).result
    twice = lpdensity(x; grid = [0.0, 0.0, 0.5], bw = 0.3, ciuniform = true, cisimul = 300, rng = Random.Xoshiro(1)).result
    @test twice[[1, 3], 8:9] == once[:, 8:9] && twice[2, 8:9] == twice[1, 8:9] && all(isfinite, twice[:, 8:9])
end

selected("rddensity") && @testset "rddensity input and display" begin
    x = Float64.(SAMPLE.x)
    r = quiet(() -> rddensity(x; all = true))
    @test r.T_q == quiet(() -> rddensity(SAMPLE, :x; all = true)).T_q
    @test nobs(r) == 1500
    # Missing values are dropped, as Stata drops them.
    xm = Union{Missing,Float64}[x; missing; NaN]
    @test quiet(() -> rddensity(xm)).T_q == quiet(() -> rddensity(x)).T_q
    @test_throws DiscontinuityError rddensity(x; h = (0.1, 0.2, 0.3))
    @test_throws DiscontinuityError rddensity(x; bino_w = -1)
    @test_throws DiscontinuityError rdplotdensity(r; plot_grid = :xs)
    @test_throws DiscontinuityError rdplotdensity(r; plot_n = 0)
    text = sprint(show, r)
    @test occursin("RD Manipulation test", text) && occursin("Robust", text) && occursin("P>|T|", text)
    @test occursin("Window Length", text)
    @test occursin("difference densities", sprint(show, rdbwdensity(x)))
    @test occursin("Robust B.C.", sprint(show, lpdensity(x; grid = [0.0], bw = 0.3)))
    @test occursin("Eff.n", sprint(show, lpbwdensity(x; grid = [0.0])))
    @test occursin("grid", sprint(show, rdplotdensity(r)))
    if !isempty(RDD_STATS)
        for (kind, d) in sort!(collect(RDD_STATS))
            @info "rddensity against Stata, $kind: $(length(d)) numbers, largest relative difference $(maximum(d))"
        end
    end
end
