# Tests of the quantile regressions behind binsqreg (qreg and bsqreg) and of binsqreg itself
# against Stata, from the fixtures test/stata/binsqreg.do writes. Deterministic numbers
# (coefficients, variances, sums of deviations, bandwidths, bins, IMSE terms, fits, intervals)
# must match to a relative 1e-9. Simulated and bootstrapped numbers are compared within
# simulation error (see the tolerances below).

const BQ = readfixture("binsqreg.csv")

# The sample with the columns binsqreg.do adds: integer weights, a string group and ten bins of x.
const BQS = merge(SAMPLE, (fw = [1 + mod(i, 3) for i in SAMPLE.id],
                           gs = [g == 1 ? "b" : g == 2 ? "a" : "c" for g in SAMPLE.g],
                           c = [1 + floor(Int, (v + 1) * 5) for v in SAMPLE.x]))

# The largest relative difference from Stata, and the count of compared numbers.
const BQSTATS = (maxrel = Ref(0.0), worst = Ref(""), count = Ref(0))

# Whether Julia's a matches Stata's b to a relative 1e-9, with an absolute floor of 1e-9 times
# `scale` (the size of the numbers b belongs to, such as the largest element of a matrix).
function qagree(a, b, what = ""; scale = 0.0)
    a, b = num(a), num(b)
    isnan(b) && return isnan(a)
    BQSTATS.count[] += 1
    d = abs(a - b)
    rel = d / max(abs(b), scale, 1e-12)
    if rel > BQSTATS.maxrel[]
        BQSTATS.maxrel[] = rel
        BQSTATS.worst[] = what
    end
    return d <= 1e-9 * max(abs(b), scale) || d <= 1e-14
end
vqagree(a, b, what = ""; scale = 0.0) =
    length(a) == length(b) && all(qagree(x, y, what; scale) for (x, y) in zip(a, b))
# A matrix, its small elements judged against its largest.
mqagree(A, B, what = "") = size(A) == size(B) && vqagree(vec(A), vec(B), what; scale = 1e-3 * maximum(abs, B))

# ----------------------------------------------------------------------------------------
# qreg and bsqreg

# The estimation sample of `qreg y xs [wt]`: rows where every variable is present, as a design
# with a constant (last, as Stata orders e(b)).
function qrdesign(y, xs; weights = nothing, weighttype = :fweight, dummies = nothing)
    cols = Any[BQS[v] for v in [y; xs; weights === nothing ? [] : [weights]; dummies === nothing ? [] : [dummies]]]
    keep = [all(c -> !ismissing(c[i]), cols) for i in eachindex(BQS.x)]
    yv = Float64.(BQS[y][keep])
    X = isempty(xs) ? zeros(length(yv), 0) : hcat([Float64.(BQS[v][keep]) for v in xs]...)
    L = if dummies === nothing
        D.LocalDesign(nothing, yv, Int[], 0, X; constant = true)
    else
        cat = Int.(BQS[dummies][keep])
        D.LocalDesign(D.dummyspline(maximum(cat)), yv, cat, 0, X; constant = true)
    end
    wt = weights === nothing ? D.Weights() : D.Weights(weighttype, Float64.(BQS[weights][keep]))
    return yv, L, wt
end

function check_qreg(f::D.QRegFit, d, spec; coef = true)
    @testset "$spec" begin
        if coef
            @test vqagree(f.b, column_(d, "b"), "$spec b"; scale = 1e-3 * maximum(abs, column_(d, "b")))
            @test mqagree(f.V, fixturematrix(d, "V"), "$spec V")
        end
        @test qagree(f.sum_adev, d["sum_adev"], "$spec sum_adev")
        @test qagree(f.N, d["N"], "$spec N")
        if haskey(d, "bwidth")
            @test qagree(f.bwidth, d["bwidth"], "$spec bwidth")
            @test qagree(f.sparsity, scalar(d, "sparsity"), "$spec sparsity")
            @test qagree(f.kbwidth, scalar(d, "kbwidth"), "$spec kbwidth")
        end
    end
end

selected("binsqreg") && @testset "binsqreg qreg" begin
    q(f) = quiet(f)
    fitq(y, xs, tau; weights = nothing, weighttype = :fweight, dummies = nothing, kw...) =
        D.qreg_fit(qrdesign(y, xs; weights, weighttype, dummies)..., tau; kw...)
    specs = [
        "qr_med" => () -> fitq(:y, [:x, :z1, :z2], 0.5),
        "qr_q25_rob" => () -> fitq(:y, [:x, :z1, :z2], 0.25; vce = :robust),
        "qr_q90_bof" => () -> fitq(:y, [:x, :z1], 0.9; bwidth = :bofinger),
        "qr_q75_cham" => () -> fitq(:y, [:x, :z2], 0.75; vce = :robust, bwidth = :chamberlain),
        "qr_resid" => () -> fitq(:y, [:x, :z1], 0.5; denmethod = :residual),
        "qr_resid_q3" => () -> fitq(:y, [:x, :z1, :z3], 0.3; denmethod = :residual, bwidth = :bofinger),
        "qr_kern_iid" => () -> fitq(:y, [:x, :z1], 0.5; denmethod = :kernel),
        "qr_kern_rob" => () -> fitq(:y, [:x, :z1], 0.5; vce = :robust, denmethod = :kernel, kernel = :epan2),
        "qr_biweight" => () -> fitq(:y, [:x, :z2], 0.6; vce = :robust, denmethod = :kernel, kernel = :biweight),
        "qr_cosine" => () -> fitq(:y, [:x, :z2], 0.4; denmethod = :kernel, kernel = :cosine, bwidth = :chamberlain),
        "qr_gaussian" => () -> fitq(:y, [:x, :z2], 0.5; vce = :robust, denmethod = :kernel, kernel = :gaussian,
                                    bwidth = :bofinger),
        "qr_parzen" => () -> fitq(:y, [:x, :z2], 0.7; denmethod = :kernel, kernel = :parzen),
        "qr_rectangle" => () -> fitq(:y, [:x, :z2], 0.5; vce = :robust, denmethod = :kernel, kernel = :rectangle),
        "qr_triangle" => () -> fitq(:y, [:x, :z2], 0.2; denmethod = :kernel, kernel = :triangle),
        "qr_fw" => () -> fitq(:y, [:x, :z1], 0.5; weights = :fw, vce = :robust),
        "qr_fw_iid" => () -> fitq(:y, [:x, :z1], 0.35; weights = :fw),
        "qr_fw_resid" => () -> fitq(:y, [:x, :z1], 0.5; weights = :fw, denmethod = :residual),
        "qr_fw_kern" => () -> fitq(:y, [:x, :z1], 0.8; weights = :fw, denmethod = :kernel, kernel = :gaussian),
        "qr_pw" => () -> fitq(:y, [:x, :z1], 0.5; weights = :w, weighttype = :pweight, vce = :robust),
        "qr_pw_kern" => () -> fitq(:y, [:x, :z2], 0.3; weights = :w, weighttype = :pweight, vce = :robust,
                                   denmethod = :kernel),
        "qr_mass" => () -> fitq(:yd, [:xd], 0.4; vce = :robust),
        "qr_dummies" => () -> fitq(:y, Symbol[], 0.37; dummies = :c, vce = :robust),
    ]
    for (spec, f) in specs
        check_qreg(q(f), BQ[spec], spec)
    end

    # The sum of weighted deviations at Stata's coefficients.
    function objective_at(y, L, wt, tau, b)
        r = y .- D.predict(L, b)
        return D.qr_objective(r, D.qr_weights(wt, length(y)), tau)
    end

    @testset "qr_dummies_med" begin
        # The median within bins of even size is any value between the two middle ones; Stata's
        # simplex and this port each report a vertex (one of the two), not always the same one.
        # Both attain the minimum, and the variance (from the fits at 0.5 -/+ h, which are
        # unique) is the same.
        y, L, wt = qrdesign(:y, Symbol[]; dummies = :c)
        f = D.qreg_fit(y, L, wt, 0.5; vce = :robust)
        d = BQ["qr_dummies_med"]
        @test !f.unique
        @test qagree(f.sum_adev, d["sum_adev"], "qr_dummies_med sum_adev")
        @test qagree(objective_at(y, L, wt, 0.5, column_(d, "b")), f.sum_adev, "qr_dummies_med Stata's objective")
        @test mqagree(f.V, fixturematrix(d, "V"), "qr_dummies_med V")
        # Each bin's fit is one of the two middle values of its y.
        fits = f.b[1:10] .+ f.b[11]
        stata = column_(d, "b")[1:10] .+ column_(d, "b")[11]
        for j in 1:10
            ys = sort(y[L.first .== j])
            m = length(ys)
            lo, hi = iseven(m) ? (ys[m÷2], ys[m÷2+1]) : (ys[(m+1)÷2], ys[(m+1)÷2])
            @test any(v -> isapprox(fits[j], v; rtol = 1e-12), (lo, hi))
            @test any(v -> isapprox(stata[j], v; rtol = 1e-12), (lo, hi))
        end
    end

    @testset "qr_binary" begin
        # A binary outcome: many rows lie on the fitted plane and the solution is not unique.
        # The minimum is the same and Stata's coefficients attain it.
        y, L, wt = qrdesign(:t, [:x, :z1])
        f = D.qreg_fit(y, L, wt, 0.5; vce = :robust)
        d = BQ["qr_binary"]
        @test qagree(f.sum_adev, d["sum_adev"], "qr_binary sum_adev")
        @test qagree(objective_at(y, L, wt, 0.5, column_(d, "b")), f.sum_adev, "qr_binary Stata's objective")
    end

    @testset "qr_boot" begin
        # bsqreg's 1,000 bootstrap samples: a standard error carries a simulation error of
        # about 2%, so two independent runs differ by more than 15% with negligible probability.
        y, L, wt = qrdesign(:y, [:x, :z1])
        f = D.qreg_fit(y, L, wt, 0.3; vce = :bootstrap, reps = 1000, rng = Random.Xoshiro(1))
        d = BQ["qr_boot"]
        @test vqagree(f.b, column_(d, "b"), "qr_boot b")
        V = fixturematrix(d, "V")
        @test all(abs.(sqrt.(diag(f.V)) ./ sqrt.(diag(V)) .- 1) .< 0.15)
        cor(A) = A ./ sqrt.(diag(A) * diag(A)')
        @test maximum(abs, cor(f.V) .- cor(V)) < 0.1
    end

    @testset "errors" begin
        y, L, wt = qrdesign(:y, [:x])
        @test_throws DiscontinuityError D.qreg_fit(y, L, wt, 1.5)
        @test_throws DiscontinuityError D.qreg_fit(y, L, wt, 0.5; vce = :robust, denmethod = :residual)
        @test_throws DiscontinuityError D.qreg_fit(y, L, D.Weights(:pweight, ones(length(y))), 0.5)
        @test_throws DiscontinuityError D.qreg_fit(y, L, D.Weights(:fweight, ones(length(y))), 0.5; vce = :bootstrap)
        # A bandwidth that reaches beyond (0, 1).
        @test_throws DiscontinuityError D.qreg_fit(y[1:20], D.LocalDesign(nothing, y[1:20], Int[], 0, zeros(20, 0); constant = true),
                                                   wt, 0.02)
    end
end

# ----------------------------------------------------------------------------------------
# binsqreg

# A column of Stata's saved data, compared with a floor scaled to the column's largest value.
colscale(v) = (a = filter(!isnan, v); isempty(a) ? 0.0 : maximum(abs, a))
cagree(a, b, what) = vqagree(a, b, what; scale = colscale(b))

# Checks the plot data. `loose` names the intervals whose width is bootstrapped (compared within
# 15%). `levels`, when given, judges the levels of a fit constant within bins (the dots and the
# centres of the CI), which need not be unique: levels(julia, stata) says whether Stata's levels
# attain the same minimum as Julia's (see `dummylevels`).
function check_qplot(r, d, spec, cvals; loose = (), levels = nothing)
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
        @test cagree(t.x[keep], sx[keep], "$spec $stub x")
        @test t.isknot == col("isknot")
        @test t.binid == col("binid")
        @test t.n == col("n")
        if hasproperty(t, :fit)
            if levels !== nothing && stub == "dots"
                @test levels(t.fit, col("fit"))
            else
                @test cagree(t.fit, col("fit"), "$spec $stub fit")
            end
        elseif stub == "CB"
            # The band is fit -/+ cval se with a simulated cval: compare the centre and the
            # standard error, each side with its own critical value.
            l, rr = col("l"), col("r")
            gidx = hasproperty(t, :group) ? [findfirst(==(g), unique(t.group)) for g in t.group] : ones(Int, length(t.x))
            cj = [r.cval_by[i] for i in gidx]
            cs = [cvals[i] for i in gidx]
            @test cagree((t.l .+ t.r) ./ 2, (l .+ rr) ./ 2, "$spec CB centre")
            @test cagree((t.r .- t.l) ./ cj, (rr .- l) ./ D.macro_number.(cs), "$spec CB width")
        else
            l, rr = col("l"), col("r")
            if levels !== nothing && stub == "CI"
                @test levels((t.l .+ t.r) ./ 2, (l .+ rr) ./ 2)
                @test cagree(t.r .- t.l, rr .- l, "$spec $stub width")
            elseif stub in loose
                @test cagree((t.l .+ t.r) ./ 2, (l .+ rr) ./ 2, "$spec $stub centre")
                ok = [isnan(a) ? isnan(b) : abs(a / b - 1) < 0.15 for (a, b) in zip(t.r .- t.l, rr .- l)]
                @test all(ok)
            else
                @test cagree(t.l, l, "$spec $stub l")
                @test cagree(t.r, rr, "$spec $stub r")
            end
        end
    end
    rows = findall(!isnan, column_(d, "sd_binid"))
    @test r.bins.binid == column_(d, "sd_binid")[rows]
    @test cagree(r.bins.left, column_(d, "sd_lef_ep")[rows], "$spec bins left")
    @test cagree(r.bins.right, column_(d, "sd_rig_ep")[rows], "$spec bins right")
    @test r.bins.n == column_(d, "sd_bin_n")[rows]
end

function check_binsqreg(r, d, spec; imse = true, kw...)
    @testset "$spec" begin
        for nm in ("N", "level", "dots_p", "dots_s", "line_p", "line_s", "ci_p", "ci_s", "cb_p", "cb_s")
            @test qagree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm")
        end
        names_ = imse ? ("nbins_by", "Nclust_by", "Ndist_by", "N_by", "imse_var_rot", "imse_bsq_rot",
                         "imse_var_dpi", "imse_bsq_dpi") : ("nbins_by", "Nclust_by", "Ndist_by", "N_by")
        for nm in names_
            @test vqagree(getfield(r, Symbol(nm)), column_(d, nm), "$spec $nm")
        end
        cvals = column_(d, "cval_by")
        @test length(cvals) == length(r.cval_by)
        for (cj, cs) in zip(r.cval_by, cvals)
            @test isnan(cj) == isnan(cs)
            isnan(cs) || @test abs(cj - cs) <= SIMTOL * cs          # simulated: within simulation error
        end
        check_qplot(r, d, spec, cvals; kw...)
    end
end

# Quantile regression on bin dummies (and controls) has many solutions when a bin's size times
# the quantile is a whole number: the bin's level may lie anywhere between two of its residuals.
# Stata's simplex and this port each report a vertex, not always the same. For the bins of `r`
# (one group), this returns a function of (Julia's levels, Stata's levels) that moves Julia's
# coefficients bin by bin to Stata's levels and checks that the sum of deviations stays at its
# minimum (each dummy touches only its bin, so the moves do not interact).
function dummylevels(r, y, x; w = nothing, tau = r.quantile)
    g = r.groups[1]
    d = D.binsdata(BQS, y, x; w)
    massbins = length(g.knot) == g.nbins                    # the knots are the mass points
    xcat = massbins ? [searchsortedfirst(g.knot, v) for v in d.x] : D.irecode_bins(d.x, g.knot)
    L = D.LocalDesign(D.dummyspline(g.nbins), d.x, xcat, 0, d.W; constant = true)
    f = D.qreg_fit(d.y, L, D.Weights(), tau; vce = :robust)
    obj(b) = D.qr_objective(d.y .- D.predict(L, b), ones(length(d.y)), tau)
    return function (ours, stata)
        b = copy(f.b)
        b[1:g.nbins] .+= stata .- ours
        return abs(obj(b) - f.sum_adev) <= 1e-12 * f.sum_adev && obj(b) >= f.sum_adev - 1e-12 * f.sum_adev
    end
end

selected("binsqreg") && @testset "binsqreg binsqreg" begin
    q(f) = quiet(f)
    sims = (nsims = NSIMS,)
    at = (z1 = 0.3, z2 = 0.6)
    specs = [
        "bq_default" => () -> binsqreg(BQS, :y, :x),
        "bq_q25_all" => () -> binsqreg(BQS, :y, :x; quantile = 0.25, line = true, ci = true, cb = true, polyreg = 2,
                                       linegrid = 5, cbgrid = 5, polyreggrid = 5, sims..., simsseed = 1),
        "bq_user" => () -> binsqreg(BQS, :y, :x; quantile = 0.6, dots = (1, 1), line = (1, 1), ci = (2, 2), cb = (2, 2),
                                    nbins = 10, linegrid = 4, cbgrid = 4, sims..., simsseed = 2),
        "bq_w" => () -> binsqreg(BQS, :y, :x; w = [:z1, :z2], dots = (0, 0), ci = (1, 1), cb = (1, 1), polyreg = 2,
                                 polyregcigrid = 3, polyreggrid = 3, nbins = 15, cbgrid = 3, sims..., simsseed = 3),
        "bq_w_median" => () -> binsqreg(BQS, :y, :x; w = [:z1, :z2], quantile = 0.75, at = :median, line = true,
                                        ci = true, linegrid = 3),
        "bq_w_zero" => () -> binsqreg(BQS, :y, :x; w = [:z1], at = 0, dots = (1, 1), ci = (2, 2), nbins = 12),
        "bq_w_user" => () -> binsqreg(BQS, :y, :x; w = [:z1, :z2], at, dots = (1, 1), line = (1, 1), ci = (2, 1),
                                      nbins = 9, linegrid = 3),
        "bq_by" => () -> binsqreg(BQS, :y, :x; by = :g, line = true, ci = true, linegrid = 3),
        "bq_by_w" => () -> binsqreg(BQS, :y, :x; w = [:z1], by = :g, dots = (1, 1), cb = (2, 2), nbins = 8, cbgrid = 3,
                                    sims..., simsseed = 4),
        "bq_by_same" => () -> binsqreg(BQS, :y, :x; by = :g, samebinsby = true, ci = true, polyreg = 1, polyreggrid = 3),
        "bq_by_string" => () -> binsqreg(BQS, :y, :x; by = :gs, quantile = 0.3, ci = (1, 1), nbins = 7),
        "bq_es" => () -> binsqreg(BQS, :y, :x; binspos = :es, ci = true, line = true, linegrid = 3),
        "bq_userknots" => () -> binsqreg(BQS, :y, :x; binspos = [-0.5, 0, 0.5], ci = (1, 1), line = (1, 1), linegrid = 3),
        "bq_deriv1_sel" => () -> binsqreg(BQS, :y, :x; w = [:z1], deriv = 1, dots = (2, 1), polyreg = 3,
                                          polyregcigrid = 2, polyreggrid = 3),
        "bq_iid" => () -> binsqreg(BQS, :y, :x; vce = :iid, dots = (1, 1), ci = (2, 2), nbins = 10),
        "bq_iid_bof" => () -> binsqreg(BQS, :y, :x; w = [:z1], vce = :iid, bwidth = :bofinger, quantile = 0.2,
                                       dots = (1, 1), ci = (1, 1), nbins = 8),
        "bq_iid_sel" => () -> binsqreg(BQS, :y, :x; vce = :iid, ci = true),
        "bq_resid" => () -> binsqreg(BQS, :y, :x; vce = :iid, denmethod = :residual, quantile = 0.4, dots = (1, 1),
                                     ci = (1, 1), nbins = 10),
        "bq_kernel" => () -> binsqreg(BQS, :y, :x; w = [:z1], denmethod = :kernel, kernel = :epan2, bwidth = :chamberlain,
                                      dots = (1, 1), ci = (2, 2), nbins = 8),
        "bq_kernel_iid" => () -> binsqreg(BQS, :y, :x; vce = :iid, denmethod = :kernel, kernel = :gaussian, quantile = 0.45,
                                          dots = (0, 0), ci = (0, 0), nbins = 10),
        "bq_fw" => () -> binsqreg(BQS, :y, :x; weights = :fw, weighttype = :fweight, ci = true, line = true, linegrid = 3),
        "bq_fw_iid" => () -> binsqreg(BQS, :y, :x; w = [:z1], weights = :fw, weighttype = :fweight, vce = :iid,
                                      dots = (1, 1), ci = (1, 1), nbins = 8),
        "bq_pw" => () -> binsqreg(BQS, :y, :x; weights = :w, quantile = 0.25, dots = (1, 1), ci = (2, 2), nbins = 10),
        "bq_pw_p0" => () -> binsqreg(BQS, :y, :x; weights = :w, quantile = 0.9, dots = (0, 0), line = (0, 0), nbins = 6,
                                     linegrid = 3),
        "bq_pw_sel" => () -> binsqreg(BQS, :y, :x; w = [:z1], weights = :w, ci = true),
        "bq_rot" => () -> binsqreg(BQS, :y, :x; binsmethod = :rot, ci = true),
        "bq_nbinsrot" => () -> binsqreg(BQS, :y, :x; binsmethod = :rot, nbinsrot = 10, line = true, linegrid = 3),
        "bq_fewobs_mass" => () -> binsqreg(BQS, :yd, :xd; w = [:z1], nbins = 40, ci = true),
        "bq_veryfew" => () -> binsqreg(BQS, :yd, :xd; w = [:z1], masspoints = :veryfew, ci = true, polyreg = 1,
                                       polyreggrid = 2),
        "bq_massoff" => () -> binsqreg(BQS, :y, :x; masspoints = :off, ci = true),
        "bq_es_massoff" => () -> binsqreg(BQS, :y, :x; masspoints = :off, binspos = :es, quantile = 0.35, nbins = 8,
                                          line = (0, 0), linegrid = 2),
        "bq_asyvar" => () -> binsqreg(BQS, :y, :x; w = [:z1], asyvar = true, dots = (0, 0), ci = (1, 1), cb = (1, 1),
                                      nbins = 10, cbgrid = 3, sims..., simsseed = 8),
        "bq_dotsgrid" => () -> binsqreg(BQS, :y, :x; dotsgrid = (:mean, 3), cigrid = 2, ci = (1, 1), nbins = 8),
        "bq_pselect" => () -> binsqreg(BQS, :y, :x; pselect = [0, 1, 2], nbins = 10, ci = true, line = true, linegrid = 3),
        "bq_q10" => () -> binsqreg(BQS, :y, :x; w = [:z2], quantile = 0.1, dots = (2, 2), line = (2, 2), ci = (3, 3),
                                   nbins = 5, linegrid = 3),
        "bq_level90" => () -> binsqreg(BQS, :y, :x; level = 90, ci = true, cb = true, cbgrid = 3, sims..., simsseed = 9),
        "bq_polyreg0" => () -> binsqreg(BQS, :y, :x; w = [:z1], polyreg = 0, polyregcigrid = 2, polyreggrid = 2,
                                        dots = (1, 1), nbins = 8),
    ]
    # Specs with fits on bin dummies and controls, whose levels need not be unique.
    dummies = Dict("bq_w" => (:y, :x, [:z1, :z2]), "bq_fewobs_mass" => (:yd, :xd, [:z1]),
                   "bq_veryfew" => (:yd, :xd, [:z1]), "bq_asyvar" => (:y, :x, [:z1]))
    for (spec, f) in specs
        r = q(f)
        opts = haskey(dummies, spec) ? (levels = dummylevels(r, dummies[spec][1], dummies[spec][2]; w = dummies[spec][3]),) : (;)
        check_binsqreg(r, BQ[spec], spec; opts...)
    end

    # Fits on bin dummies without controls: the few-observations case on mass points and on
    # clusters, and ci(0 0). Both reports attain the minimum.
    for (spec, f, y, x) in [
            ("bq_mass", () -> binsqreg(BQS, :yd, :xd; ci = true, line = true, linegrid = 3), :yd, :xd),
            ("bq_cluster", () -> binsqreg(BQS, :y, :x; vce = :cluster, cluster = :cl, ci = true), :y, :x),
            ("bq_p0_ci", () -> binsqreg(BQS, :y, :x; dots = (0, 0), ci = (0, 0), nbins = 10), :y, :x)]
        r = q(f)
        check_binsqreg(r, BQ[spec], spec; levels = dummylevels(r, y, x))
    end

    @testset "bq_deriv1" begin
        # The band of a derivative: Stata's critical value keeps the constant in the standard
        # error, which a derivative does not involve; STATA_HDFE_CONSTANT[] reproduces it. Here
        # the constant moves the critical value by 0.6% (3.049 against 3.068 from the same
        # draws), less than the simulation error the comparison with Stata allows.
        f() = q(() -> binsqreg(BQS, :y, :x; deriv = 1, dots = (2, 2), line = (2, 2), ci = (3, 3), cb = (3, 3), nbins = 8,
                               linegrid = 3, cbgrid = 3, sims..., simsseed = 5))
        D.STATA_HDFE_CONSTANT[] = true
        stata = try f() finally D.STATA_HDFE_CONSTANT[] = false end
        check_binsqreg(stata, BQ["bq_deriv1"], "bq_deriv1")
        r = f()
        @test abs(r.cval_by[1] - BQ["bq_deriv1"]["cval_by[1 1]"]) <= SIMTOL * r.cval_by[1]
        @test r.cval_by[1] != stata.cval_by[1]
        @test cagree((r.cb.l .+ r.cb.r) ./ 2, (stata.cb.l .+ stata.cb.r) ./ 2, "bq_deriv1 own band centre")
    end

    @testset "bq_boot" begin
        # Bootstrapped variances (1,000 samples on each side): the centres are exact, the
        # widths agree within 15% (see qr_boot).
        r = q(() -> binsqreg(BQS, :y, :x; vce = :bootstrap, reps = 1000, dots = (1, 1), ci = (2, 2), polyreg = 1,
                             polyregcigrid = 2, polyreggrid = 2, nbins = 8, simsseed = 7))
        check_binsqreg(r, BQ["bq_boot"], "bq_boot"; loose = ("CI", "polyCI"))
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; vce = :bootstrap, weights = :fw, weighttype = :fweight)
    end

    @testset "bq_iid_massoff" begin
        # With vce(iid) binsqreg.ado means to select the bins with vce(ols) but passes vce(iid)
        # on, which regress rejects (r(198)) once the DPI selector no longer clusters on mass
        # points. The port selects with vce(ols): its bins are binsregselect's, and its plot is
        # Stata's binsqreg at that number of bins.
        @test BQ["bq_iid_massoff"]["_rc"] == 198
        r = q(() -> binsqreg(BQS, :y, :x; vce = :iid, masspoints = :off, ci = true))
        sel = BQ["bq_iid_massoff_sel"]
        @test r.nbins_by[1] == sel["nbinsdpi"]
        @test qagree(r.imse_bsq_dpi[1], sel["imse_bsq_dpi"], "bq_iid_massoff imse_bsq_dpi")
        @test qagree(r.imse_var_dpi[1], sel["imse_var_dpi"], "bq_iid_massoff imse_var_dpi")
        check_binsqreg(r, BQ["bq_iid_massoff_J"], "bq_iid_massoff_J"; imse = false)
    end

    @testset "bq_q333_fw" begin
        # With weights binsqreg_fit takes the bin quantiles from `collapse (p33)`: the
        # percentile rounded to a whole number. The port takes the 0.333 quantile; Stata's
        # numbers are the 33rd percentiles.
        r = q(() -> binsqreg(BQS, :y, :x; weights = :fw, weighttype = :fweight, quantile = 0.333, dots = (0, 0), nbins = 5))
        d = BQ["bq_q333_fw"]
        rows, n = sdrows(d, "dots")
        stata = sdcolumn(d, "dots_fit", n)[rows]
        dd = D.binsdata(BQS, :y, :x; weights = :fw, weighttype = :fweight)
        xcat = D.irecode_bins(dd.x, r.groups[1].knot)
        pct(p) = [(i = findall(==(j), xcat); D.qr_pctile(dd.y[i], dd.wt.w[i], p)) for j in 1:5]
        @test cagree(pct(33.0), stata, "bq_q333_fw Stata's p33")
        @test cagree(r.dots.fit, pct(33.3), "bq_q333_fw p33.3")
        @test r.dots.fit != stata
        @test cagree(r.dots.x, sdcolumn(d, "dots_x", n)[rows], "bq_q333_fw x")
    end

    @testset "vectors, errors, display and plot" begin
        keep = .!ismissing.(BQS.y) .& .!ismissing.(BQS.z1)
        y, x, z1 = Float64.(BQS.y[keep]), Float64.(BQS.x[keep]), Float64.(BQS.z1[keep])
        a = q(() -> binsqreg(y, x; w = z1, quantile = 0.3, ci = (1, 1), nbins = 10))
        b = q(() -> binsqreg(BQS, :y, :x; w = [:z1], quantile = 0.3, ci = (1, 1), nbins = 10))
        @test a.ci.l == b.ci.l && a.dots.fit == b.dots.fit
        @test nobs(a) == length(y)
        r = q(() -> binsqreg(BQS, :y, :x; by = :g, line = true, ci = true, cb = true, polyreg = 1, polyregcigrid = 2, nsims = 200))
        s = sprint(show, r)
        @test occursin("Binscatter plot, quantile", s) && occursin("Group: g = 3", s)
        RB = Base.loaded_modules[Base.PkgId(Base.UUID("3cdcf5f2-1ef4-517c-9805-6587b60abb01"), "RecipesBase")]
        series = RB.apply_recipe(Dict{Symbol,Any}(), r)
        @test length(series) == 3 * 6                       # band, dots, line, poly, CI, poly CI per group
        @test series[2].args == (r.groups[1].dots.x, r.groups[1].dots.fit)
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; quantile = 1.2)
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; weights = :w, weighttype = :aweight)
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; weights = :w, vce = :iid, nbins = 10)
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; vce = :robust, denmethod = :residual, nbins = 10)
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; vce = :cluster)
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; dots = (1, 2))
        @test_throws DiscontinuityError binsqreg(BQS, :y, :x; kernel = :boxcar)
        # binsqreg has no absorb() (binsqreg.ado does not parse it).
        @test_throws MethodError binsqreg(BQS, :y, :x; absorb = :g)
    end
end

# ----------------------------------------------------------------------------------------
# The solver on what the fixtures do not hold: tied outcomes, the scale and level of y, and
# its answer when no optimal vertex is reached. And the family's rules for clusters and for
# values that are not finite.

# The warnings a call logs, and its value.
function warned(f)
    logs, value = Test.collect_test_logs(f; min_level = Logging.Warn)
    return [l.message for l in logs], value
end

selected("binsqreg") && @testset "binsqreg ties, scale and level" begin
    q(f) = quiet(f)
    rng = Random.Xoshiro(7)
    n = 20_000
    x = rand(rng, n)
    e = randn(rng, n)
    y = 3 .* x .+ e .+ 1

    @testset "a discrete outcome" begin
        # A 0 to 6 scale puts thousands of rows on the fitted plane. The simplex steps used to
        # cycle on them (at 2,000 rows to their cap, with a warning each fit; at 20,000 the fits
        # at tau -/+ h, solved without the rows set aside, were unbounded and the call failed).
        yi = clamp.(round.(y), 0, 6)
        msgs, r = warned(() -> binsqreg(yi[1:2000], x[1:2000]; quantile = 0.3, nbins = 20, ci = (1, 1)))
        @test !any(m -> occursin("converge", m), msgs)
        @test all(isfinite, r.ci.l) && all(r.ci.l .<= r.ci.r)
        r = q(() -> binsqreg(yi, x; quantile = 0.3, nbins = 20, ci = (1, 1)))
        @test all(isfinite, r.ci.l) && all(r.ci.l .<= r.ci.r)
        b = q(() -> binsqreg(Float64.(yi .>= 3), x; nbins = 20, ci = (1, 1)))          # a binary outcome
        @test all(isfinite, b.ci.l)
        # Most residuals of a binary fit are zero, so the solver's scale cannot be a median.
        yb = Float64.(rand(Random.Xoshiro(7), 2000) .< 0.3 .+ 0.4 .* x[1:2000])
        @test all(isfinite, q(() -> binsqreg(yb, x[1:2000]; quantile = 0.3, nbins = 20, ci = (1, 1))).ci.l)
        # A bin whose fits at tau -/+ h coincide has no estimated density there, and invsym
        # drops its column from the robust variance, as in Stata: the band is the fit itself
        # there. The critical value is taken over the other points; it used to be NaN, and the
        # whole band with it.
        r = q(() -> binsqreg(yi[1:2000], x[1:2000]; quantile = 0.3, nbins = 20, dots = (0, 0), cb = (0, 0),
                             rng = Random.Xoshiro(1)))
        width = filter(!isnan, r.cb.r .- r.cb.l)              # (the knots of a step function are NaN)
        @test isfinite(r.cval_by[1]) && any(iszero, width) && any(>(0), width) && all(>=(0), width)
        # On bin dummies the minimum is known: each bin at a quantile of its own outcomes.
        d = D.binsdata(yi, x, zeros(n, 0), nothing, :pweight, nothing, nothing)
        xcat = [clamp(ceil(Int, 10 * v), 1, 10) for v in d.x]
        L = D.LocalDesign(D.dummyspline(10), d.x, xcat, 0, d.W; constant = true)
        for tau in (0.3, 0.5)
            f = D.qreg_fit(d.y, L, D.Weights(), tau; vce = :robust)
            best = sum(1:10) do j
                ys = sort(d.y[xcat .== j])
                c = ys[clamp(ceil(Int, tau * length(ys)), 1, length(ys))]
                sum(v -> (v - c) * (v < c ? tau - 1 : tau), ys)
            end
            @test f.sum_adev ≈ best rtol = 1e-12
        end
    end

    @testset "the scale and level of y" begin
        # Quantile regression of a y + c is a times that of y, plus c. The solver's tolerances
        # are in units of the least-squares residuals, so the fit is: to rounding for a, and to
        # the rounding of y + c itself for c (1e7 leaves y nine digits).
        fit(v) = q(() -> binsqreg(v, x; nbins = 20, line = (1, 1))).line.fit
        gap(a, b) = maximum(abs(u - v) for (u, v) in zip(a, b) if !isnan(v))
        base = fit(y)
        @test gap(fit(1e-8 .* y) ./ 1e-8, base) < 1e-12
        @test gap(fit(1e6 .* y) ./ 1e6, base) < 1e-12
        @test gap(fit(y .+ 1e7) .- 1e7, base) < 1e-7
        @test gap(fit(y .- 1e7) .+ 1e7, base) < 1e-7
        # A point above the fit can move further up without moving the fit: one outlier, of any
        # size, changes nothing (it used to cost digits from 1e9, the fit itself from 1e12).
        i = argmax(y)
        outlier(v) = (yy = copy(y); yy[i] = v; fit(yy))
        at10 = outlier(10.0)
        for v in (1e9, 1e12, 1e15, 1e300)
            @test gap(outlier(v), at10) < 1e-12
        end
        # An outcome on a plane of the design: every row is on the fit.
        xs = sort(x[1:500])
        L = D.LocalDesign(nothing, xs, Int[], 0, reshape(xs, :, 1); constant = true)
        b, = D.qr_coef(2 .* xs .+ 1, L, ones(500), 0.4, D.qr_kept(L, nothing))
        @test b ≈ [2.0, 1.0] rtol = 1e-12
    end

    @testset "no optimal vertex" begin
        # With rows set aside the rest can be unbounded: the steps say so (and qr_coef then puts
        # the rows back) rather than handing back the vertex they stopped at.
        u = e[1:50] .- sum(e[1:50]) / 50
        R = D.QRRows(D.LocalDesign(nothing, u, Int[], 0, zeros(50, 0); constant = true), [1], 1)
        p = D.qr_perturbation(50)
        status, B, b, _ = D.qr_simplex!([1], u, R, ones(50), 0.5, [0.0], fill(1e-12, 50), p)
        @test status === :optimal && abs(b[1] - (sort(u)[25] + sort(u)[26]) / 2) <= (sort(u)[26] - sort(u)[25]) / 2 + 1e-12
        status, = D.qr_simplex!([1], u, R, ones(50), 0.5, [40.0], fill(1e-12, 50), p)
        @test status === :unbounded
        # A pilot far from the fit (the residuals of a line that is not close to it) sets rows
        # aside on the wrong side: they come back, and the answer is the one without a pilot.
        d = D.binsdata(y[1:3000], x[1:3000], zeros(3000, 0), nothing, :pweight, nothing, nothing)
        L = D.LocalDesign(nothing, d.x, Int[], 0, reshape(d.x, :, 1); constant = true)
        kept = D.qr_kept(L, nothing)
        b0 = D.qr_coef(d.y, L, ones(3000), 0.5, kept)[1]
        for c in ([0.0, 0.0], [8.0, -1.0], [-3.0, 4.0], [3.0, 2.0], [1.0, 1.5])
            @test D.qr_coef(d.y, L, ones(3000), 0.5, kept; pilot = d.y .- D.predict(L, c))[1] ≈ b0 rtol = 1e-12
        end
    end

    @testset "clusters" begin
        # A cluster column asks for cluster-robust inference, as in the rest of the package:
        # without a vce it is vce = :cluster (which binsqreg.ado replaces by robust, the
        # clusters counting towards the effective sample size), and another vce is replaced.
        a = q(() -> binsqreg(BQS, :y, :x; vce = :cluster, cluster = :cl, ci = true))
        msgs, b = warned(() -> binsqreg(BQS, :y, :x; cluster = :cl, ci = true))
        @test b.Nclust_by == a.Nclust_by && !ismissing(b.Nclust_by[1])
        @test b.nbins_by == a.nbins_by && b.ci.l == a.ci.l && b.vce === :robust
        @test any(m -> occursin("vce(cluster) not allowed", m), msgs)
        for v in (:iid, :bootstrap, :robust)
            msgs, c = warned(() -> binsqreg(BQS, :y, :x; vce = v, cluster = :cl, ci = true))
            @test any(m -> occursin("Switching to vce = :cluster", m), msgs)
            @test c.vce === :robust && c.Nclust_by == a.Nclust_by && c.ci.l == a.ci.l
        end
        @test ismissing(q(() -> binsqreg(BQS, :y, :x; nbins = 5)).Nclust_by[1])
    end

    @testset "values that are not finite" begin
        # NaN and the infinities are missing values, in every column.
        m = length(BQS.x)
        withbad(v, i, bad) = [j == i ? bad : u for (j, u) in enumerate(v)]
        gone(v, rows) = [j in rows ? missing : u for (j, u) in enumerate(v)]
        rows = [11, 12, 13, 14, 15]
        bad = merge(BQS, (y = withbad(withbad(BQS.y, 11, Inf), 12, NaN), x = withbad(BQS.x, 13, -Inf),
                          z1 = withbad(BQS.z1, 14, NaN), w = withbad(BQS.w, 15, Inf)))
        clean = merge(BQS, (y = gone(BQS.y, rows),))
        f(t) = q(() -> binsqreg(t, :y, :x; w = [:z1], weights = :w, nbins = 8, dots = (1, 1), ci = (1, 1)))
        a, b = f(bad), f(clean)
        @test a.N == b.N && a.dots.fit == b.dots.fit && a.ci.l == b.ci.l
        cl = Vector{Union{Missing,Float64}}(BQS.cl)
        nan = [ismissing(v) ? NaN : v for v in cl]
        g(c) = q(() -> binsqreg(BQS.y, BQS.x; vce = :cluster, cluster = c, ci = true)).Nclust_by
        @test g(nan) == g(cl)
    end
end

selected("binsqreg") && @testset "binsqreg options and edge cases" begin
    q(f) = quiet(f)
    # The command runs on concrete options (binsreg's BinsOptions and its own four), so it is
    # compiled once however the keywords are written.
    instances(f, types) = count(mi -> mi !== nothing && mi.specTypes <: Tuple{typeof(f),types...},
                                collect(Base.specializations(which(f, types))))
    for kw in ((;), (; ci = true), (; ci = (2, 2), quantile = 0.25), (; nbins = 8, level = 90, quantile = 1 // 4),
               (; nbins = 8, line = (1, 1), linegrid = Int32(3), vce = "iid"), (; dots = false, line = true, denmethod = "kernel"))
        q(() -> binsqreg(BQS, :y, :x; kw...))
    end
    @test instances(D.binsqreg_data, (D.BinsData, D.BinsOptions, Float64, Symbol, Symbol, Symbol, Int)) == 1
    @test_throws MethodError binsqreg(BQS, :y, :x; nosuchoption = 1)
    @test_throws DiscontinuityError binsqreg(BQS, :y, :x; quantile = 1.5)
    # at as a number sets every control; with one control it is that control's value (it used
    # to become a zero-dimensional array, which the fit could not take).
    a = q(() -> binsqreg(BQS, :y, :x; w = :z1, at = 1000.0, nbins = 8, dots = (1, 1)))
    b = q(() -> binsqreg(BQS, :y, :x; w = :z1, at = [1000.0], nbins = 8, dots = (1, 1)))
    @test a.dots.fit == b.dots.fit
    # Empty bins without the check that turns the fits off, and a band without draws: errors
    # that say so, where there were BoundsErrors.
    keep = .!ismissing.(BQS.y)
    y, x = Float64.(BQS.y[keep]), Float64.(BQS.x[keep])
    xgap = [v < 0 ? v - 5 : v + 5 for v in x]
    @test_throws DiscontinuityError binsqreg(y, xgap; binspos = :es, nbins = 20, masspoints = :off, quiet = true)
    @test_throws DiscontinuityError binsqreg(y, x; nbins = 5, cb = (1, 1), nsims = 0, quiet = true)
    # The solver boxes no variable. A closure that captures a variable assigned more than once
    # boxes it, and every use becomes dynamic: `level` in qr_coef, read and written for every
    # row, made binsqreg at 200,000 rows half as slow again (0.107 s against 0.065 s).
    boxed = String[]
    for name in names(D; all = true)
        any(s -> occursin(s, string(name)), ("qr_coef", "qr_variance", "qr_simplex", "qr_interior", "qr_startbasis", "qreg_fit")) || continue
        for m in methods(getfield(D, name))
            parentmodule(m) === D && occursin("Core.Box", string(Base.uncompressed_ast(m))) && push!(boxed, "$(m.name), line $(m.line)")
        end
    end
    @test isempty(boxed)
end
