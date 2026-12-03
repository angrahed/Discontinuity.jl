# Tests of binslogit, binsprobit and binsglm against Stata's binsreg 2.2, from the fixtures
# test/stata/binsglm.do writes on test/fixtures/binsglm_sample.csv.
#
# Stata's fits are maximum likelihood by ml, which stops on its own tolerances. Where Stata's
# estimates are converged its numbers are matched to a relative 1e-9 (STRICT): logit and probit
# run with tolerances of 1e-14, and glm run by IRLS to convergence. At ml's default tolerances
# they are not: logit and probit leave fitted probabilities up to 2e-5 from the optimum, and
# glm's ml, whose gradient stalls near 1e-7 however tight the tolerances, coefficients up to
# 2e-6 of their size (eng_gamma_oim); for families whose dispersion glm estimates, its ml also
# scales the variance by the dispersion at the previous iterate (up to 1.4e-4 off). Each fit
# here is checked to be the optimum (its score is zero to 1e-10 of the scores' scale), and the
# numbers Stata reports by default are compared loosely (LOOSE, LOOSE_PHI). The binscatter specs
# run both ways in binsglm.do: as Stata runs them, compared loosely, and converged ("<spec>_t";
# for binsglm only with canonical links, where IRLS reports the observed information), compared
# to STRICT. Simulated critical values are compared within simulation error (SIMTOL,
# test/binsreg.jl).

const GL = readfixture("binsglm.csv")
const GS = readtable(joinpath(FIXTURES, "binsglm_sample.csv"))

const STRICT = 1e-9
const LOOSE = 1e-4          # ml at its default tolerances (largest gap 2e-5, lg_nolink_deriv2)
const LOOSE_PHI = 2e-4      # glm's ml with an estimated dispersion and vce = :oim

# The largest relative gap and the count of comparisons, by tolerance.
const GLSTATS = Dict{Float64,Tuple{Float64,String,Int}}()

# Whether Julia's a matches Stata's b to a relative rtol (absolute 1e-12 near zero). The loose
# comparisons measure the gap relative to |b| or one, whichever is larger: they compare fitted
# means, probabilities and slopes of order one on this sample, and a value near zero carries an
# optimiser's absolute error.
function gagree(a, b, what, rtol)
    a, b = num(a), num(b)
    isnan(b) && return isnan(a)
    d = abs(a - b)
    scale = rtol > STRICT ? max(abs(b), 1.0) : abs(b)
    rel = d / max(scale, 1e-3)
    gap, where, n = get(GLSTATS, rtol, (0.0, "", 0))
    GLSTATS[rtol] = rel > gap ? (rel, what, n + 1) : (gap, where, n + 1)
    return d <= rtol * scale || d <= 1e-12
end
gvagree(a, b, what, rtol) = length(a) == length(b) && all(gagree(x, y, what, rtol) for (x, y) in zip(a, b))

# A variance matrix against Stata's, each element's gap relative to the geometric mean of its
# row's and column's variances (so that covariances near zero are compared on the variances'
# scale, not their own).
function vmatagree(V, S, what, rtol)
    size(V) == size(S) || return false
    ok = true
    for i in axes(S, 1), j in axes(S, 2)
        rel = abs(V[i, j] - S[i, j]) / sqrt(S[i, i] * S[j, j])
        gap, where, n = get(GLSTATS, rtol, (0.0, "", 0))
        GLSTATS[rtol] = rel > gap ? (rel, what, n + 1) : (gap, where, n + 1)
        ok &= rel <= rtol
    end
    return ok
end

# ----------------------------------------------------------------------------------------
# The fits on their own: logit, probit and glm on 1, x, x^2, x^3 and z1, without a constant.

function engine(y::Symbol, cmd, family, link; vce = :robust, weights = nothing, weighttype = :pweight)
    keep = .!ismissing.(getproperty(GS, y)) .& .!ismissing.(GS.z1)
    vce === :cluster && (keep .&= .!ismissing.(GS.cl))
    x = Float64.(GS.x[keep])
    X = hcat(ones(length(x)), x, x .^ 2, x .^ 3, Float64.(GS.z1[keep]))
    L = D.LocalDesign(nothing, x, Int[], 0, X)
    wt = weights === nothing ? D.Weights() : D.Weights(weighttype, Float64.(getproperty(GS, weights)[keep]))
    cl = vce === :cluster ? D.clustercodes(GS.cl[keep]) : nothing
    m = D.glmmodel(cmd, family, link, false)
    yv = Float64.(getproperty(GS, y)[keep])
    return D.glmfit(yv, L, wt, m; vce, cluster = cl), (L, wt, m, yv)
end

# The largest score of a fit at its estimates, relative to the sum of the absolute values of its
# terms.
function relscore(fit, (L, wt, m, y))
    η = D.predict(L, fit.b)
    yv = D.glmoutcome(m, y)
    r, scale = zeros(D.ncols(L)), zeros(D.ncols(L))
    for i in eachindex(y)
        μ = D.linkinv(m.link, η[i])
        s = (yv[i] - μ) * D.linkinv1(m.link, η[i]) / first(D.variance(m.family, μ))
        c = D.hasweights(wt) ? wt.w[i] : 1.0
        for a in 1:D.ncols(L)
            r[a] += c * s * L.V[a, i]
            scale[a] += abs(c * s * L.V[a, i])
        end
    end
    return maximum(abs.(r) ./ scale)
end

function glmdeviance(fit, (L, wt, m, y))
    η = D.predict(L, fit.b)
    return sum(D.devunit(m.family, y[i], D.linkinv(m.link, η[i])) for i in eachindex(y))
end

selected("binsglm") && @testset "binsglm fits" begin
    # spec, outcome, command, family, link, keywords, and for glm what its IRLS run gives to
    # STRICT: :bV the coefficients and variance, :b the coefficients only (IRLS's variance of a
    # non-canonical link's robust fit is built on the expected information).
    specs = [
        ("eng_logit_robust", :yb, :binslogit, :binomial, :logit, (;), :none),
        ("eng_logit_oim", :yb, :binslogit, :binomial, :logit, (vce = :oim,), :none),
        ("eng_logit_opg", :yb, :binslogit, :binomial, :logit, (vce = :opg,), :none),
        ("eng_logit_cluster", :yb, :binslogit, :binomial, :logit, (vce = :cluster,), :none),
        ("eng_logit_pw", :yb, :binslogit, :binomial, :logit, (weights = :w,), :none),
        ("eng_logit_pw_cluster", :yb, :binslogit, :binomial, :logit, (weights = :w, vce = :cluster), :none),
        ("eng_logit_fw", :yb, :binslogit, :binomial, :logit, (weights = :fw, weighttype = :fweight), :none),
        ("eng_logit_fw_oim", :yb, :binslogit, :binomial, :logit, (weights = :fw, weighttype = :fweight, vce = :oim), :none),
        ("eng_logit_fw_opg", :yb, :binslogit, :binomial, :logit, (weights = :fw, weighttype = :fweight, vce = :opg), :none),
        ("eng_logit_fw_cluster", :yb, :binslogit, :binomial, :logit, (weights = :fw, weighttype = :fweight, vce = :cluster), :none),
        ("eng_probit_robust", :yb, :binsprobit, :binomial, :probit, (;), :none),
        ("eng_probit_oim", :yb, :binsprobit, :binomial, :probit, (vce = :oim,), :none),
        ("eng_probit_pw_cl", :yb, :binsprobit, :binomial, :probit, (weights = :w, vce = :cluster), :none),
        ("eng_gauss_robust", :yn, :binsglm, :gaussian, nothing, (;), :bV),
        ("eng_gauss_oim", :yn, :binsglm, :gaussian, nothing, (vce = :oim,), :bV),
        ("eng_gauss_opg", :yn, :binsglm, :gaussian, nothing, (vce = :opg,), :bV),
        ("eng_gauss_fw_oim", :yn, :binsglm, :gaussian, nothing, (weights = :fw, weighttype = :fweight, vce = :oim), :bV),
        ("eng_gauss_log_oim", :yg, :binsglm, :gaussian, :log, (vce = :oim,), :bV),
        ("eng_bin_logit", :yb, :binsglm, :binomial, nothing, (;), :bV),
        ("eng_bin_probit_oim", :yb, :binsglm, :binomial, :probit, (vce = :oim,), :bV),
        ("eng_bin_cloglog", :yb, :binsglm, :binomial, :cloglog, (;), :b),
        ("eng_bin_loglog_oim", :yb, :binsglm, :binomial, :loglog, (vce = :oim,), :bV),
        ("eng_pois_robust", :yc, :binsglm, :poisson, nothing, (;), :bV),
        ("eng_pois_oim", :yc, :binsglm, :poisson, nothing, (vce = :oim,), :bV),
        ("eng_pois_cluster", :yc, :binsglm, :poisson, nothing, (vce = :cluster,), :bV),
        ("eng_pois_fw_opg", :yc, :binsglm, :poisson, nothing, (weights = :fw, weighttype = :fweight, vce = :opg), :bV),
        ("eng_pois_pw", :yc, :binsglm, :poisson, nothing, (weights = :w,), :bV),
        ("eng_pois_sqrt_oim", :yc, :binsglm, :poisson, (:power, 0.5), (vce = :oim,), :bV),
        ("eng_gamma_oim", :yg, :binsglm, :gamma, nothing, (vce = :oim,), :bV),
        ("eng_ig_log_oim", :yg, :binsglm, :igaussian, :log, (vce = :oim,), :bV),
        ("eng_nb_log_oim", :yc, :binsglm, (:nbinomial, 1), :log, (vce = :oim,), :bV),
        ("eng_nb2_log_rob", :yc, :binsglm, (:nbinomial, 2), :log, (;), :b),
    ]
    for (spec, y, cmd, family, link, kw, irls) in specs
        fit, design = engine(y, cmd, family, link; kw...)
        @testset "$spec" begin
            @test relscore(fit, design) < 1e-10
            if cmd === :binsglm
                d = GL[spec * "_irls"]
                @test gvagree(fit.b, vec(fixturematrix(d, "b")), "$spec irls b", STRICT)
                irls === :bV && @test vmatagree(fit.V, fixturematrix(d, "V"), "$spec irls V", STRICT)
                # glm's ml as binsglm runs it.
                d = GL[spec]
                phi = !D.fixedscale(D.glmfamily(family)) && get(kw, :vce, :robust) === :oim
                @test gvagree(fit.b, vec(fixturematrix(d, "b")), "$spec ml b", LOOSE)
                @test vmatagree(fit.V, fixturematrix(d, "V"), "$spec ml V", phi ? LOOSE_PHI : LOOSE)
            else
                d = GL[spec]
                @test gvagree(fit.b, vec(fixturematrix(d, "b")), "$spec b", STRICT)
                @test vmatagree(fit.V, fixturematrix(d, "V"), "$spec V", STRICT)
            end
        end
    end

    @testset "eng_gamma_log" begin
        # Gamma with the log link: IRLS, which converges slowly for a non-canonical link, stops
        # with coefficients 6e-8 from the optimum, so only the variance it computes from the
        # observed information is compared (to the precision that leaves).
        for (spec, kw) in (("eng_gamma_log_oim", (vce = :oim,)), ("eng_gamma_log_rob", (;)))
            fit, design = engine(:yg, :binsglm, :gamma, :log; kw...)
            @test relscore(fit, design) < 1e-10
            d = GL[spec * "_irls"]
            @test gvagree(fit.b, vec(fixturematrix(d, "b")), "$spec irls b", 1e-7)
            haskey(kw, :vce) && @test vmatagree(fit.V, fixturematrix(d, "V"), "$spec irls V", 1e-8)
            d = GL[spec]
            @test gvagree(fit.b, vec(fixturematrix(d, "b")), "$spec ml b", LOOSE)
            @test vmatagree(fit.V, fixturematrix(d, "V"), "$spec ml V", haskey(kw, :vce) ? LOOSE_PHI : LOOSE)
        end
    end

    @testset "eng_bin_opower" begin
        # Stata's glm does not reach the optimum with the odds-power link: at its ml estimates
        # its own gradient is 0.01 (e(gradient)), and both its ml and its IRLS fits have a larger
        # deviance than this port's, whose score is zero. The coefficients differ by 4e-4.
        fit, design = engine(:yb, :binsglm, :binomial, (:opower, 0.5); vce = :oim)
        @test relscore(fit, design) < 1e-10
        dev = glmdeviance(fit, design)
        for spec in ("eng_bin_opower", "eng_bin_opower_irls")
            d = GL[spec]
            @test dev < d["deviance"] - 1e-7
            b = vec(fixturematrix(d, "b"))
            @test glmdeviance((b = b,), design) ≈ d["deviance"] rtol = 1e-12
            @test gvagree(fit.b, b, "$spec b", 1e-3)
        end
        @test maximum(abs, fixturematrix(GL["eng_bin_opower"], "gradient")) > 1e-3
    end
end

# ----------------------------------------------------------------------------------------
# binslogit, binsprobit, binsglm

function check_glmplot(r, d, spec, rtol, cvals)
    for (stub, t) in (("dots", r.dots), ("line", r.line), ("poly", r.poly), ("polyCI", r.polyci),
                      ("CI", r.ci), ("CB", r.cb))
        rows, n = sdrows(d, stub)
        if isempty(rows)
            @test t === nothing
            continue
        end
        @test t !== nothing && length(t.x) == length(rows)
        (t === nothing || length(t.x) != length(rows)) && continue
        col(nm) = sdcolumn(d, "$(stub)_$nm", n)[rows]
        sx = col("x")
        keep = .!isnan.(sx)                     # CI_x is empty in Stata's few-observations case
        @test gvagree(t.x[keep], sx[keep], "$spec $stub x", STRICT)
        @test t.isknot == col("isknot")
        @test t.binid == col("binid")
        @test t.n == col("n")
        if hasproperty(t, :fit)
            @test gvagree(t.fit, col("fit"), "$spec $stub fit", rtol)
        elseif stub == "CB"
            # fit -/+ cval se with a simulated cval: the centre, and the width over each side's cval.
            l, rr = col("l"), col("r")
            gidx = hasproperty(t, :group) ? [findfirst(==(g), unique(t.group)) for g in t.group] : ones(Int, length(t.x))
            cj = [r.cval_by[i] for i in gidx]
            cs = [cvals[i] for i in gidx]
            @test gvagree((t.l .+ t.r) ./ 2, (l .+ rr) ./ 2, "$spec CB centre", rtol)
            @test gvagree((t.r .- t.l) ./ cj, (rr .- l) ./ D.macro_number.(cs), "$spec CB width", rtol)
        else
            @test gvagree(t.l, col("l"), "$spec $stub l", rtol)
            @test gvagree(t.r, col("r"), "$spec $stub r", rtol)
        end
    end
    rows = findall(!isnan, sdcolumn(d, "binid", length(column_(d, "sd_binid"))))
    @test r.bins.binid == column_(d, "sd_binid")[rows]
    @test gvagree(r.bins.left, column_(d, "sd_lef_ep")[rows], "$spec bins left", STRICT)
    @test gvagree(r.bins.right, column_(d, "sd_rig_ep")[rows], "$spec bins right", STRICT)
    @test r.bins.n == column_(d, "sd_bin_n")[rows]
end

# What Stata leaves in e(): degrees, bins and the selection's IMSE terms are deterministic
# and do not depend on the fits; the critical values are simulated; the plot data are the fits.
function check_binsglm(r, d, spec, rtol)
    for nm in ("N", "level", "dots_p", "dots_s", "line_p", "line_s", "ci_p", "ci_s", "cb_p", "cb_s")
        @test gagree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm", STRICT)
    end
    for nm in ("nbins_by", "Nclust_by", "Ndist_by", "N_by", "imse_var_rot", "imse_bsq_rot", "imse_var_dpi", "imse_bsq_dpi")
        @test gvagree(getfield(r, Symbol(nm)), column_(d, nm), "$spec $nm", STRICT)
    end
    cvals = column_(d, "cval_by")
    @test length(cvals) == length(r.cval_by)
    for (cj, cs) in zip(r.cval_by, cvals)
        @test isnan(cj) == isnan(cs)
        isnan(cs) || @test abs(cj - cs) <= SIMTOL * cs
    end
    check_glmplot(r, d, spec, rtol, cvals)
end

const GSIMS = (nsims = NSIMS,)
const AT = (z1 = 0.3, z2 = 0.6)

# spec => (the tolerance of the converged twin, nothing where binsglm.do runs none; the tolerance
# of the run as Stata runs it; the call)
const GLSPECS = [
    "lg_default" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x)),
    "lg_all" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; line = true, ci = true, cb = true, polyreg = 2, polyregcigrid = 3,
                                              linegrid = 5, cbgrid = 5, polyreggrid = 5, GSIMS..., simsseed = 1)),
    "lg_user" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; dots = (1, 1), line = (1, 1), ci = (2, 2), cb = (2, 2), nbins = 10,
                                               linegrid = 4, cbgrid = 4, GSIMS..., simsseed = 2)),
    "lg_w" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1, :z2], dots = (0, 0), ci = (1, 1), cb = (1, 1), polyreg = 2,
                                            polyregcigrid = 3, polyreggrid = 3, nbins = 12, cbgrid = 3, GSIMS..., simsseed = 3)),
    "lg_w_median" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1, :z2], at = :median, line = true, ci = true, linegrid = 3)),
    "lg_w_zero" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], at = 0, dots = (1, 1), ci = (2, 2), nbins = 10)),
    "lg_w_user" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1, :z2], at = AT, dots = (1, 1), line = (1, 1), ci = (2, 1),
                                                 nbins = 9, linegrid = 3)),
    "lg_by" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; by = :g, line = true, ci = true, linegrid = 3)),
    "lg_by_w" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], by = :g, dots = (1, 1), cb = (2, 2), nbins = 8, cbgrid = 3,
                                               GSIMS..., simsseed = 4)),
    "lg_by_same" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; by = :g, samebinsby = true, ci = true, polyreg = 1, polyreggrid = 3)),
    "lg_deriv1" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; deriv = 1, dots = (2, 2), line = (2, 2), ci = (3, 3), cb = (3, 3),
                                                 nbins = 8, linegrid = 3, cbgrid = 3, GSIMS..., simsseed = 5)),
    "lg_deriv1_w" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], deriv = 1, dots = (1, 1), ci = (2, 2), polyreg = 3,
                                                   polyregcigrid = 2, polyreggrid = 3, nbins = 8)),
    "lg_deriv1_avar" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], deriv = 1, asyvar = true, dots = (1, 1), ci = (2, 2),
                                                      cb = (2, 2), nbins = 8, cbgrid = 2, GSIMS..., simsseed = 6)),
    "lg_nolink" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; nolink = true, line = true, ci = true, polyreg = 1, polyregcigrid = 2,
                                                 linegrid = 3)),
    "lg_nolink_deriv2" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], nolink = true, deriv = 2, dots = (2, 2), ci = (3, 3),
                                                        polyreg = 3, polyregcigrid = 2, nbins = 6)),
    "lg_fw" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; weights = :fw, weighttype = :fweight, ci = true, line = true, linegrid = 3)),
    "lg_pw" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; weights = :w, dots = (1, 1), ci = (2, 2), nbins = 10)),
    "lg_pw_median" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], weights = :w, at = :median, dots = (1, 1), ci = (1, 1),
                                                    nbins = 8)),
    "lg_cluster" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; vce = :cluster, cluster = :cl, ci = true, cb = true, cbgrid = 3,
                                                  GSIMS..., simsseed = 7)),
    "lg_cluster_fw" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z2], weights = :fw, weighttype = :fweight, vce = :cluster,
                                                     cluster = :cl, dots = (1, 1), ci = (1, 1), nbins = 8)),
    "lg_oim" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; vce = :oim, ci = true)),
    "lg_opg" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; vce = :opg, dots = (1, 1), ci = (1, 1), nbins = 8)),
    "lg_oim_massoff_J" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; vce = :oim, masspoints = :off, ci = true,
                                                        nbins = Int(GL["lg_oim_massoff_J"]["nbins_by[1 1]"]))),
    "lg_rot" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; binsmethod = :rot, ci = true)),
    "lg_es" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; binspos = :es, ci = true, line = true, linegrid = 3)),
    "lg_userknots" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; binspos = [-0.5, 0, 0.5], ci = (1, 1), line = (1, 1), linegrid = 3)),
    "lg_mass" => (STRICT, LOOSE, () -> binslogit(GS, :ybd, :xd; ci = true, line = true, linegrid = 3)),
    "lg_veryfew" => (STRICT, LOOSE, () -> binslogit(GS, :ybd, :xd; masspoints = :veryfew, ci = true, polyreg = 1, polyreggrid = 2)),
    "lg_fewobs" => (STRICT, LOOSE, () -> binslogit(GS, :ybd, :xd; nbins = 40, ci = true)),
    "lg_fewobs_w" => (STRICT, LOOSE, () -> binslogit(GS, :ybd, :xd; w = [:z1], deriv = 1, nbins = 40, ci = true)),
    "lg_dotsgrid" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; dotsgrid = (:mean, 3), cigrid = 2, ci = (1, 1), nbins = 8)),
    "lg_p0_avar" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], asyvar = true, dots = (0, 0), ci = (0, 0), cb = (0, 0),
                                                  nbins = 10, cigrid = (:mean, 2), cbgrid = 2, GSIMS..., simsseed = 8)),
    "lg_p0_w" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; w = [:z1], dots = (0, 0), ci = (0, 0), nbins = 10, cigrid = 2)),
    "lg_level90" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; level = 90, ci = true, cb = true, cbgrid = 3, GSIMS..., simsseed = 9)),
    "lg_line_s0" => (STRICT, LOOSE, () -> binslogit(GS, :yb, :x; dots = (1, 0), line = (1, 0), cb = (2, 0), nbins = 6, linegrid = 2,
                                                  cbgrid = 2, GSIMS..., simsseed = 10)),
    "pr_default" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x)),
    "pr_all" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x; line = true, ci = true, cb = true, polyreg = 2, polyregcigrid = 3,
                                               linegrid = 3, cbgrid = 3, polyreggrid = 3, GSIMS..., simsseed = 11)),
    "pr_w_deriv1" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x; w = [:z1], deriv = 1, dots = (1, 1), line = (1, 1), ci = (2, 2),
                                                    polyreg = 2, polyregcigrid = 2, nbins = 8, linegrid = 3)),
    "pr_nolink" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x; nolink = true, ci = true, line = true, linegrid = 3)),
    "pr_cluster_pw" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x; weights = :w, vce = :cluster, cluster = :cl, ci = true)),
    "pr_by" => (1e-8, LOOSE, () -> binsprobit(GS, :yb, :x; by = :g, ci = (1, 1), nbins = 7)),
    "pr_oim_fw" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x; weights = :fw, weighttype = :fweight, vce = :oim, dots = (1, 1),
                                                  ci = (1, 1), nbins = 8)),
    "pr_mass" => (STRICT, LOOSE, () -> binsprobit(GS, :ybd, :xd; ci = true)),
    "pr_fewobs" => (STRICT, LOOSE, () -> binsprobit(GS, :ybd, :xd; w = [:z1], nbins = 40, ci = true)),
    "pr_avar" => (STRICT, LOOSE, () -> binsprobit(GS, :yb, :x; w = [:z1], asyvar = true, dots = (1, 1), ci = (2, 2), nbins = 8)),
    "gl_gauss" => (STRICT, LOOSE, () -> binsglm(GS, :yn, :x; ci = true, line = true, linegrid = 3)),
    "gl_gauss_oim" => (STRICT, LOOSE, () -> binsglm(GS, :yn, :x; w = [:z1], vce = :oim, dots = (1, 1), ci = (1, 1), nbins = 8)),
    "gl_gauss_log" => (nothing, LOOSE, () -> binsglm(GS, :yg, :x; family = :gaussian, link = :log, dots = (1, 1), ci = (1, 1), nbins = 8)),
    "gl_gauss_massoff_J" => (STRICT, LOOSE, () -> binsglm(GS, :yn, :x; vce = :oim, masspoints = :off, ci = true,
                                                        nbins = Int(GL["gl_gauss_massoff_J"]["nbins_by[1 1]"]))),
    "gl_bin" => (STRICT, LOOSE, () -> binsglm(GS, :yb, :x; family = :binomial, ci = true, line = true, linegrid = 3)),
    "gl_bin_probit" => (nothing, LOOSE, () -> binsglm(GS, :yb, :x; family = :binomial, link = :probit, ci = true, cb = true, cbgrid = 3,
                                                    GSIMS..., simsseed = 12)),
    "gl_bin_cloglog" => (nothing, LOOSE, () -> binsglm(GS, :yb, :x; w = [:z1], family = :binomial, link = :cloglog, dots = (1, 1),
                                                     ci = (1, 1), polyreg = 2, polyregcigrid = 2, nbins = 8)),
    "gl_bin_loglog" => (nothing, LOOSE, () -> binsglm(GS, :yb, :x; family = :binomial, link = :loglog, deriv = 1, dots = (1, 1),
                                                    ci = (2, 2), nbins = 8)),
    "gl_pois" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; family = :poisson, line = true, ci = true, cb = true, polyreg = 2,
                                             polyregcigrid = 2, linegrid = 3, cbgrid = 3, polyreggrid = 3, GSIMS..., simsseed = 13)),
    "gl_pois_deriv" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; w = [:z1, :z2], family = :poisson, deriv = 1, dots = (1, 1),
                                                   ci = (2, 2), polyreg = 2, polyregcigrid = 2, nbins = 8)),
    "gl_pois_sqrt" => (nothing, LOOSE, () -> binsglm(GS, :yc, :x; family = :poisson, link = (:power, 0.5), dots = (1, 1), ci = (1, 1),
                                                   nbins = 8)),
    "gl_pois_ident" => (nothing, LOOSE, () -> binsglm(GS, :yc, :x; family = :poisson, link = :identity, dots = (1, 1), ci = (1, 1),
                                                    nbins = 8)),
    "gl_pois_nolink" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; w = [:z1], family = :poisson, nolink = true, deriv = 2,
                                                    dots = (2, 2), ci = (3, 3), nbins = 6)),
    "gl_pois_by_pw" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; weights = :w, family = :poisson, by = :g, ci = (1, 1), nbins = 6)),
    "gl_pois_cluster" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; family = :poisson, vce = :cluster, cluster = :cl, ci = true)),
    "gl_pois_opg_fw" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; weights = :fw, weighttype = :fweight, family = :poisson,
                                                    vce = :opg, dots = (1, 1), ci = (1, 1), nbins = 8)),
    "gl_pois_mass" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :xd; family = :poisson, ci = true)),
    "gl_pois_fewobs" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :xd; w = [:z1], family = :poisson, nbins = 40, ci = true)),
    "gl_pois_avar" => (STRICT, LOOSE, () -> binsglm(GS, :yc, :x; w = [:z1], family = :poisson, asyvar = true, deriv = 1,
                                                  dots = (1, 1), ci = (2, 2), nbins = 8)),
    "gl_gamma" => (STRICT, LOOSE, () -> binsglm(GS, :yg, :x; family = :gamma, ci = true)),
    "gl_gamma_log_oim" => (nothing, LOOSE_PHI, () -> binsglm(GS, :yg, :x; w = [:z1], family = :gamma, link = :log, vce = :oim,
                                                           dots = (1, 1), ci = (1, 1), nbins = 8)),
    "gl_ig_log" => (nothing, LOOSE, () -> binsglm(GS, :yg, :x; family = :igaussian, link = :log, dots = (1, 1), ci = (1, 1), nbins = 8)),
    "gl_ig" => (STRICT, LOOSE, () -> binsglm(GS, :yg, :x; family = :igaussian, dots = (1, 1), ci = (1, 1), nbins = 6)),
    "gl_nb" => (nothing, LOOSE, () -> binsglm(GS, :yc, :x; family = (:nbinomial, 1), link = :log, ci = true)),
    "gl_nb2_fw" => (nothing, LOOSE, () -> binsglm(GS, :yc, :x; weights = :fw, weighttype = :fweight, family = (:nbinomial, 2),
                                                link = :log, ci = (1, 1), nbins = 8)),
]

selected("binsglm") && @testset "binsglm binscatter" begin
    for (spec, (twin, loose, f)) in GLSPECS
        r = quiet(f)
        @testset "$spec" begin
            check_binsglm(r, GL[spec], spec, loose)
            twin === nothing || check_binsglm(r, GL[spec * "_t"], spec * "_t", twin)
        end
    end

    @testset "dots of bin dummies" begin
        # Without controls, a logit or probit on bin dummies fits each bin's share of ones
        # exactly. In pr_by_t, Stata's probit stops 4e-9 from it in one bin even with
        # tolerances of 1e-14 (hence that spec's 1e-8 above).
        for f in (binslogit, binsprobit)
            r = quiet(() -> f(GS, :yb, :x; by = :g, ci = (1, 1), nbins = 7))
            for (k, g) in enumerate(r.groups)
                keep = .!ismissing.(GS.yb) .& (GS.g .== g.value)
                bin = D.irecode_bins(Float64.(GS.x[keep]), g.knot)
                ys = Float64.(GS.yb[keep])
                @test g.dots.fit ≈ [sum(ys[bin .== j]) / count(==(j), bin) for j in 1:g.nbins] rtol = 1e-12
            end
        end
    end

    @testset "lg_pselect" begin
        # Two degrees tie for the number of bins closest to nbins = 10 (DPI: 14 bins for p = 0,
        # 6 for p = 1), and Mata's sort() breaks the tie at random: Stata took p = 1, the port
        # takes the first. Stata's numbers follow from the port with Stata's pair forced (a
        # pselect of that pair twice, so that selection still runs).
        d = GL["lg_pselect"]
        sel = quiet(() -> binsregselect(GS, :yb, :x; pselect = [0, 1, 2], nbins = 10))
        dist = [abs(j - 10) for j in sel.m_nbinsdpi]
        tied = findall(==(minimum(dist)), dist)
        @test length(tied) == 2 && d["dots_p"] in sel.m_p[tied]
        r = quiet(() -> binslogit(GS, :yb, :x; pselect = [0, 1, 2], nbins = 10, ci = true, line = true, linegrid = 3))
        @test (r.dots_p, r.dots_s) == (sel.m_p[tied[1]], sel.m_s[tied[1]])
        p = Int(d["dots_p"])
        stata = quiet(() -> binslogit(GS, :yb, :x; pselect = [p, p], nbins = 10, ci = true, line = true, linegrid = 3))
        check_binsglm(stata, d, "lg_pselect", LOOSE)
        check_binsglm(stata, GL["lg_pselect_t"], "lg_pselect_t", STRICT)
    end

    @testset "selection with vce = :oim" begin
        # binslogit.ado and binsglm.ado mean to select bins with vce(ols) when the fits use
        # vce(oim) or vce(opg) (their local `vce_select`) but pass vce(oim) to binsregselect,
        # whose regress rejects it unless mass points override it: with masspoints(off) Stata
        # fails. The port selects with :ols; its fits equal Stata's at that number of bins.
        for (spec, y, f) in (("lg_oim_massoff", :yb, binslogit), ("gl_gauss_massoff", :yn, binsglm))
            @test haskey(GL[spec], "_rc") && haskey(GL[spec * "_t"], "_rc")
            r = quiet(() -> f(GS, y, :x; vce = :oim, masspoints = :off, ci = true))
            sel = quiet(() -> binsregselect(GS, y, :x; vce = :ols, masspoints = :off))
            @test r.nbins_by == [sel.nbinsdpi] == [GL[spec * "_J"]["nbins_by[1 1]"]]
            @test r.imse_bsq_dpi == [sel.imse_bsq_dpi]
            check_glmplot(r, GL[spec * "_J_t"], spec, STRICT, [NaN])
        end
    end

    @testset "gl_bin_opower" begin
        # As for the fit on its own, Stata's glm stops short of the optimum with the odds-power
        # link: its fitted probabilities differ from this port's by up to 1e-4.
        r = quiet(() -> binsglm(GS, :yb, :x; family = :binomial, link = (:opower, 0.5), dots = (1, 1), ci = (1, 1), nbins = 8))
        check_binsglm(r, GL["gl_bin_opower"], "gl_bin_opower", 1e-3)
    end

    @testset "errors Stata reports" begin
        # deriv = 2 with the inverse link: binslogit.ado prints the error and stops with a bare
        # `exit` (return code 0, no results); binsglm.ado's family and link checks exit with 198.
        @test GL["lg_err_deriv2"]["n_scalars"] == 0
        @test_throws DiscontinuityError binslogit(GS, :yb, :x; deriv = 2, dots = (2, 2), nbins = 6)
        @test GL["gl_err_deriv2"]["n_scalars"] == 0
        @test_throws DiscontinuityError binsglm(GS, :yc, :x; family = :poisson, deriv = 2, dots = (2, 2), nbins = 6)
        for (spec, call) in (("gl_err_nbcanon", () -> binsglm(GS, :yc, :x; family = :nbinomial)),
                             ("gl_err_binom2", () -> binsglm(GS, :yb, :x; family = (:binomial, 2))),
                             ("gl_err_link", () -> binsglm(GS, :yb, :x; family = :binomial, link = :nbinomial)))
            @test GL[spec]["_rc"] == 198
            @test_throws DiscontinuityError call()
        end
    end

    @testset "vectors, display, plot and input" begin
        keep = .!ismissing.(GS.yb) .& .!ismissing.(GS.z1)
        y, x, z1 = Float64.(GS.yb[keep]), Float64.(GS.x[keep]), Float64.(GS.z1[keep])
        a = quiet(() -> binslogit(y, x; w = z1, ci = (1, 1), nbins = 10))
        b = quiet(() -> binslogit(GS, :yb, :x; w = [:z1], ci = (1, 1), nbins = 10))
        @test a.ci.l == b.ci.l && a.dots.fit == b.dots.fit
        c = quiet(() -> binsglm(y, x; family = :binomial, w = z1, ci = (1, 1), nbins = 10))
        @test c.dots.fit ≈ b.dots.fit rtol = 1e-12
        @test quiet(() -> binsprobit(y, x; nbins = 5)).dots.fit ≈ quiet(() -> binsprobit(GS, :yb, :x; nbins = 5, w = [:z1], at = 0)).dots.fit rtol = 0.2
        # logit and probit read any nonzero outcome as one.
        @test quiet(() -> binslogit(2 .* y, x; nbins = 5)).dots.fit == quiet(() -> binslogit(y, x; nbins = 5)).dots.fit
        s = sprint(show, b)
        @test occursin("Binscatter plot, logit model", s) && occursin("# of bins", s)
        s = sprint(show, quiet(() -> binsglm(GS, :yc, :x; family = :poisson, by = :g, nbins = 5)))
        @test occursin("Binscatter plot, generalized linear model\nFamily: Poisson\nLink: Log", s) && occursin("Group: g = 3", s)
        @test occursin("probit model", sprint(show, quiet(() -> binsprobit(GS, :yb, :x; nbins = 5))))
        r = quiet(() -> binslogit(GS, :yb, :x; by = :g, line = true, ci = true, cb = true, polyreg = 1, polyregcigrid = 2, nsims = 200))
        RB = Base.loaded_modules[Base.PkgId(Base.UUID("3cdcf5f2-1ef4-517c-9805-6587b60abb01"), "RecipesBase")]
        series = RB.apply_recipe(Dict{Symbol,Any}(), r)
        @test length(series) == 3 * 6
        @test series[2].args == (r.groups[1].dots.x, r.groups[1].dots.fit)
        @test nobs(r) == r.N
        @test (b.cmd, b.family, b.link, b.familyt, b.linkt, b.nolink) == ("binslogit", :binomial, :logit, "Bernoulli", "Logit", false)
        g = quiet(() -> binsglm(GS, :yg, :x; family = :igaussian, nbins = 5))
        @test (g.link, g.power, g.linkt) == (:power, -2.0, "Power(-2)")
        @test quiet(() -> binsglm(GS, :yc, :x; family = (:nbinomial, 2), link = :log, nbins = 5)).alpha == 2.0
        @test_throws DiscontinuityError binslogit(GS, :yb, :x; weights = :w, weighttype = :aweight)
        @test_throws DiscontinuityError binsglm(GS, :yb, :x; family = :weibull)
        @test_throws DiscontinuityError binsglm(GS, :yb, :x; family = :binomial, link = :sqrt)
        @test_throws DiscontinuityError binsglm(GS, :yn, :x; family = :poisson)              # negative counts
        @test_throws DiscontinuityError binslogit(GS, :yb, :x; vce = :hc3)
        @test_throws DiscontinuityError binslogit(GS, :yb, :x; weights = :w, vce = :oim, nbins = 5)
        # These commands have no absorb().
        @test_throws MethodError binslogit(GS, :yb, :x; absorb = :g)
    end
end

# ----------------------------------------------------------------------------------------
# Fits without a finite maximum, start values, and bins without observations.

selected("binsglm") && @testset "binsglm limits and starts" begin
    # The warnings a call logs, and its value.
    function logged(f)
        logs, value = Test.collect_test_logs(f; min_level = Logging.Warn)
        return [l.message for l in logs], value
    end
    rng = Random.Xoshiro(3)
    n = 2000
    x = rand(rng, n)
    bin = [clamp(ceil(Int, 10 * v), 1, 10) for v in x]         # ten bins of equal width, as binspos below
    knots = collect(0.1:0.1:0.9)
    # A binary outcome that is 0 in the first bin and 1 in the last four.
    y = [b == 1 ? 0.0 : b >= 7 ? 1.0 : Float64(rand(rng) < 0.15 * b) for b in bin]
    share = [sum(y[bin .== j]) / count(==(j), bin) for j in 1:10]
    edge = [1; 7:10]
    mid = 2:6

    @testset "bins of zeros and of ones" begin
        # The likelihood of such a bin has no maximum: its fit goes to 0 or 1. The port used to
        # stop where the probability rounds to 1 - 1.1e-16 and report that with an interval of
        # [1, 1] (Stata drops the bin's dummy and plots 0.5). The limit is reported, without a
        # standard error; the other bins are fitted on their own rows, as Stata fits them.
        for f in (binslogit, binsprobit)
            msgs, r = logged(() -> f(y, x; binspos = knots, ci = (0, 0)))
            @test any(m -> occursin("edge of its range", m), msgs)
            @test r.dots.fit[edge] == [0.0, 1.0, 1.0, 1.0, 1.0]
            @test r.dots.fit[mid] ≈ share[mid] rtol = 1e-10
            @test all(isnan, r.ci.l[edge]) && all(isnan, r.ci.r[edge])
            # The other bins' interval: the delta method on the robust variance of a bin's
            # index, 1 / (n p (1 - p) f(index)^2) times N / (N - 1) over the rows fitted, for logit.
            if f === binslogit
                N = count(in(mid), bin)
                se = [sqrt(N / (N - 1) * share[j] * (1 - share[j]) / count(==(j), bin)) for j in mid]
                @test (r.ci.r[mid] .- r.ci.l[mid]) ./ 2 ≈ D.norminvcdf(0.975) .* se rtol = 1e-9
            end
        end
        r = quiet(() -> binslogit(y, x; binspos = knots, ci = (0, 0), nolink = true))
        @test r.dots.fit[edge] == [-Inf, Inf, Inf, Inf, Inf] && all(isnan, r.ci.l[edge])
        @test r.dots.fit[mid] ≈ log.(share[mid] ./ (1 .- share[mid])) rtol = 1e-10
        # Splines of degree one: the columns under which every outcome is 0 or 1 take the
        # limit, and so do the points they reach.
        r = quiet(() -> binslogit(y, x; binspos = knots, dots = (1, 1), ci = (1, 1)))
        @test r.dots.fit[edge] == [0.0, 1.0, 1.0, 1.0, 1.0] && all(isnan, r.ci.l[edge])
        @test all(v -> 0 < v < 1, r.dots.fit[mid]) && all(isfinite, r.ci.l[mid])
        @test all(isnan, quiet(() -> binslogit(y, x; binspos = knots, dots = (1, 1), deriv = 1)).dots.fit[edge])
        # The band's critical value is taken over the points with sampling error. A point that
        # only limit columns reach has none (its t is 0/0, which Mata's colmax passes over); it
        # used to make the critical value, and so every bound of the band, NaN.
        for kw in ((; cb = (1, 1)), (; cb = (1, 1), nolink = true), (; cb = (1, 1), deriv = 1))
            r = quiet(() -> binslogit(y, x; binspos = knots, rng = Random.Xoshiro(1), kw...))
            inband = in(2:6).(r.cb.binid) .& .!r.cb.isknot         # (a derivative has none at a knot)
            @test isfinite(r.cval_by[1]) && r.cval_by[1] > 1
            @test all(isfinite, r.cb.l[inband]) && all(r.cb.l[inband] .< r.cb.r[inband])
            @test all(isnan, r.cb.l[in(7:10).(r.cb.binid)])
        end
        V = [1.0 0.3 0.0; 0.3 2.0 0.0; 0.0 0.0 0.0]
        X = [rand(Random.Xoshiro(9), 20, 2) zeros(20); zeros(5, 2) ones(5)]
        se = D.predse(X, V)
        @test count(iszero, se) == 5
        c = D.critical_value(Random.Xoshiro(4), X, se, V, 200, 0.95)
        @test isfinite(c) && c == D.critical_value(Random.Xoshiro(4), X[1:20, :], se[1:20], V, 200, 0.95)
        @test isnan(D.critical_value(Random.Xoshiro(4), X[21:25, :], se[21:25], V, 200, 0.95))
        # The few-observations case takes the same fit.
        xd = round.(x; digits = 1)
        yd = [v <= 0.1 ? 0.0 : v >= 0.8 ? 1.0 : Float64(rand(rng) < v) for v in xd]
        r = quiet(() -> binslogit(yd, xd; nbins = 20, ci = true))
        @test r.dots.fit[[1, 2, 9, 10, 11]] == [0.0, 0.0, 1.0, 1.0, 1.0] && all(isnan, r.ci.l[[1, 2, 9, 10, 11]])
        @test all(isfinite, r.ci.l[3:8])
        # Counts: a bin of zeros has mean zero (the port used to stop after 100 iterations).
        yc = [b == 1 ? 0.0 : Float64(count(_ -> rand(rng) < 0.2, 1:b)) for b in bin]
        for family in (:poisson, (:nbinomial, 1.0))
            r = quiet(() -> binsglm(yc, x; family, link = :log, binspos = knots, ci = (0, 0)))
            @test r.dots.fit[1] == 0.0 && isnan(r.ci.l[1])
            @test r.dots.fit[2:10] ≈ [sum(yc[bin .== j]) / count(==(j), bin) for j in 2:10] rtol = 1e-10
            @test all(isfinite, r.ci.l[2:10])
        end
        # An outcome that is one throughout: every bin at its limit.
        @test quiet(() -> binslogit(ones(n), x; binspos = knots)).dots.fit == ones(10)
    end

    @testset "a fit that cannot go on is not a fit" begin
        # A control that predicts the outcome perfectly: no column is at a limit on its own, the
        # coefficients run off and the deviance stops falling. That used to count as arrival.
        z = Float64.(rand(rng, n) .< 0.3)
        yz = [z[i] == 1 ? 1.0 : Float64(rand(rng) < 0.4) for i in 1:n]
        @test_throws DiscontinuityError quiet(() -> binslogit(yz, x; w = z, nbins = 5))
        @test_throws DiscontinuityError quiet(() -> binsprobit(yz, x; w = z, nbins = 5))
    end

    @testset "start values" begin
        # glm's start, (y + mean of y) / 2, is outside the log link's domain for an outcome
        # below minus its mean: the port threw a DomainError. A gaussian fit with the log link
        # on bin dummies is the bins' means.
        yn = exp.(x) .+ 2 .* randn(rng, n)
        @test minimum(yn) < -sum(yn) / n
        means = [sum(yn[bin .== j]) / count(==(j), bin) for j in 1:10]
        r = quiet(() -> binsglm(yn, x; family = :gaussian, link = :log, binspos = knots))
        @test r.dots.fit ≈ means rtol = 1e-8
        r = quiet(() -> binsglm(yn, x; family = :gaussian, link = (:power, 0.5), binspos = knots))
        @test r.dots.fit ≈ means rtol = 1e-8
        # Counts above one under a link for probabilities have no fit: an error, not a DomainError.
        @test_throws DiscontinuityError quiet(() -> binsglm(3 .+ round.(abs.(yn)), x; family = :poisson, link = :logit, binspos = knots))
    end

    @testset "empty bins" begin
        # With an empty bin and masspoints = :off (which skips the check for them) Stata's
        # binsglm_plotmat stops on a subscript error (r(3301)); the port names the cause.
        xg = [v < 0.5 ? 0.8 * v : 0.2 + 0.8 * v for v in x]                 # nothing in (0.4, 0.6)
        yg = Float64.(rand(rng, n) .< 0.3 .+ 0.4 .* xg)
        @test_throws DiscontinuityError quiet(() -> binslogit(yg, xg; nbins = 10, binspos = :es, masspoints = :off))
        @test_throws DiscontinuityError quiet(() -> binslogit(yg, xg; nbins = 10, binspos = :es, masspoints = :off, nolink = true))
    end

    @testset "values that are not finite" begin
        withbad(v, i, bad) = [j == i ? bad : u for (j, u) in enumerate(v)]
        gone(v, rows) = [j in rows ? missing : u for (j, u) in enumerate(v)]
        rows = [11, 12, 13, 14, 15]
        @test !any(i -> ismissing(GS.yb[i]) || ismissing(GS.z1[i]), rows)
        bad = merge(GS, (yb = withbad(withbad(GS.yb, 11, Inf), 12, NaN), x = withbad(GS.x, 13, -Inf),
                         z1 = withbad(GS.z1, 14, NaN), w = withbad(GS.w, 15, Inf)))
        clean = merge(GS, (yb = gone(GS.yb, rows),))
        f(t) = quiet(() -> binslogit(t, :yb, :x; w = [:z1], weights = :w, nbins = 8, dots = (1, 1), ci = (1, 1)))
        a, b = f(bad), f(clean)
        @test a.N == b.N && a.dots.fit == b.dots.fit && a.ci.l == b.ci.l
    end
end

if selected("binsglm")
    for (tol, (gap, where, n)) in sort(collect(GLSTATS); by = first)
        @info "binsglm: $n comparisons at rtol $tol; largest relative gap $(round(gap; sigdigits = 2)) ($where)"
    end
end
