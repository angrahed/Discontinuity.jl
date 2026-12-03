# Tests of binsregselect, binsreg, binstest and binspwc against Stata's binsreg 2.2, from the
# fixtures test/stata/binsreg.do writes. Deterministic numbers (bins, knots, selected numbers of
# bins, IMSE terms, fits, intervals, test statistics) must match to a relative 1e-9. Stata
# simulates the uniform bands' critical values and the tests' p-values with its own random
# numbers; those specs run 20,000 draws on both sides, and the Julia value must lie within
# simulation error of Stata's (see SIMTOL).

const BR = readfixture("binsreg.csv")

# The sample with the columns binsreg.do adds: integer weights and a string group.
const BS = merge(SAMPLE, (fw = [1 + mod(i, 3) for i in SAMPLE.id],
                          gs = [g == 1 ? "b" : g == 2 ? "a" : "c" for g in SAMPLE.g]))

# Simulation error: 20,000 draws give a p-value a standard error of at most 0.0035 and a 95%
# critical value of a supremum one of about 0.003, so a difference between two independent runs
# beyond 0.02 (0.02 relative for critical values) is more than four standard errors.
const SIMTOL = 0.02
const NSIMS = 20_000

# The largest relative difference from Stata, and the count of compared numbers.
const BRSTATS = (maxrel = Ref(0.0), worst = Ref(""), count = Ref(0))

num(v) = ismissing(v) || v === nothing ? NaN : Float64(v)

# Whether Julia's a matches Stata's b to a relative 1e-9 (absolute 1e-12 near zero).
const AGREE_RTOL = Ref(1e-9)
function agree(a, b, what = "")
    a, b = num(a), num(b)
    isnan(b) && return isnan(a)
    BRSTATS.count[] += 1
    d = abs(a - b)
    rel = d / max(abs(b), 1e-3)
    if rel > BRSTATS.maxrel[]
        BRSTATS.maxrel[] = rel
        BRSTATS.worst[] = what
    end
    return d <= AGREE_RTOL[] * abs(b) || d <= 1e-12
end

vagree(a, b, what = "") = length(a) == length(b) && all(agree(x, y, what) for (x, y) in zip(a, b))

# A fixture's scalar, NaN if Stata left it missing or did not set it.
scalar(d, name) = get(d, name, NaN)
column_(d, name) = (m = fixturematrix(d, name); m === nothing ? Float64[] : vec(m))

# Stata's knots from binsregselect with binspos(es): xmin + (i - 1) / J, not spanning x.
stata_es_knots(xmin, J) = [D.macro_number(xmin + D.macro_number(1 / J) * (i - 1)) for i in 1:J+1]

# When degree and smoothness are selected, binsregselect takes the pair whose number of bins is
# closest to nbins by Mata's sort(), which orders ties at random (two calls on the same vector
# can pick different pairs). Where pairs tie, Stata's pick must be one of them; the port takes
# the first.
function check_pair(r, d, spec, method, matname)
    p, s = getfield(r, Symbol("p" * method)), getfield(r, Symbol("s" * method))
    sp, ss = scalar(d, "p" * method), scalar(d, "s" * method)
    if r.selectJ
        @test agree(p, sp, "$spec p$method") && agree(s, ss, "$spec s$method")
        return
    end
    J = getfield(r, Symbol(matname))
    dist = [ismissing(j) ? Inf : abs(j - r.nbins) for j in J]
    tied = findall(==(minimum(dist)), dist)
    @test (p, s) == (r.m_p[tied[1]], r.m_s[tied[1]])
    @test any((r.m_p[i], r.m_s[i]) == (sp, ss) for i in tied)
end

function check_select(r, d, spec)
    @testset "$spec" begin
        for nm in ("N", "Ndist", "Nclust", "deriv", "nbinsrot_poly", "nbinsrot_regul", "nbinsrot_uknot",
                   "nbinsdpi", "nbinsdpi_uknot")
            @test agree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm")
        end
        # The reported IMSE terms are those of the chosen pair (by ROT-POLY and DPI); where
        # Stata broke a tie differently they belong to another pair (see sel_rot_pselect).
        for (method, terms) in (("rot_poly", ("imse_bsq_rot", "imse_var_rot")), ("dpi", ("imse_bsq_dpi", "imse_var_dpi")))
            samepair = getfield(r, Symbol("p" * method)) == scalar(d, "p" * method) &&
                       getfield(r, Symbol("s" * method)) == scalar(d, "s" * method)
            samepair || continue
            for nm in terms
                @test agree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm")
            end
        end
        for (method, m) in (("rot_poly", "m_nbinsrot_poly"), ("rot_regul", "m_nbinsrot_regul"),
                            ("rot_uknot", "m_nbinsrot_uknot"), ("dpi", "m_nbinsdpi"), ("dpi_uknot", "m_nbinsdpi_uknot"))
            check_pair(r, d, spec, method, m)
        end
        for nm in ("m_p", "m_s", "m_nbinsrot_poly", "m_nbinsrot_regul", "m_nbinsrot_uknot", "m_nbinsdpi",
                   "m_nbinsdpi_uknot", "m_imse_bsq_rot", "m_imse_var_rot", "m_imse_bsq_dpi", "m_imse_var_dpi")
            @test vagree(getfield(r, Symbol(nm)), column_(d, nm), "$spec $nm")
        end
        knot = column_(d, "knot")
        if isempty(r.knot)
            @test all(isnan, knot)
        elseif r.placement == "Evenly-spaced"
            # binsregselect.ado's evenly spaced knots step by 1 / J from xmin; this port's span
            # [xmin, xmax].
            J = length(r.knot) - 1
            @test vagree(stata_es_knots(r.knot[1], J), knot, "$spec knot")
            @test r.knot == D.es_knots(r.knot[1], r.knot[end], J)
            @test isapprox(r.knot[end], maximum(skipmissing(BS.x)); atol = 1e-12)
        else
            @test vagree(r.knot, knot, "$spec knot")
        end
    end
end

selected("binsreg") && @testset "binsreg binsregselect" begin
    q(f) = quiet(f)
    specs = [
        "sel_default" => () -> binsregselect(BS, :y, :x),
        "sel_w" => () -> binsregselect(BS, :y, :x; w = [:z1, :z2]),
        "sel_p1" => () -> binsregselect(BS, :y, :x; bins = (1, 1)),
        "sel_p2s1_w" => () -> binsregselect(BS, :y, :x; w = [:z1, :z2, :z3], bins = (2, 1)),
        "sel_p3" => () -> binsregselect(BS, :y, :x; bins = (3, 3)),
        "sel_p1s0" => () -> binsregselect(BS, :y, :x; bins = (1, 0)),
        "sel_rot" => () -> binsregselect(BS, :y, :x; binsmethod = :rot),
        "sel_rot_p2" => () -> binsregselect(BS, :y, :x; w = [:z1], binsmethod = :rot, bins = (2, 2)),
        "sel_es" => () -> binsregselect(BS, :y, :x; binspos = :es),
        "sel_es_p1" => () -> binsregselect(BS, :y, :x; w = [:z1], binspos = :es, bins = (1, 1)),
        "sel_deriv1" => () -> binsregselect(BS, :y, :x; deriv = 1, bins = (2, 2)),
        "sel_deriv1_p3" => () -> binsregselect(BS, :y, :x; w = [:z1], deriv = 1, bins = (3, 2)),
        "sel_deriv2_es" => () -> binsregselect(BS, :y, :x; deriv = 2, bins = (3, 3), binspos = :es),
        "sel_aw" => () -> binsregselect(BS, :y, :x; weights = :w),
        "sel_aw_p1" => () -> binsregselect(BS, :y, :x; w = [:z1], weights = :w, bins = (1, 1)),
        "sel_pw" => () -> binsregselect(BS, :y, :x; weights = :w, weighttype = :pweight, bins = (1, 1)),
        "sel_fw" => () -> binsregselect(BS, :y, :x; weights = :fw, weighttype = :fweight),
        "sel_fw_p2" => () -> binsregselect(BS, :y, :x; w = [:z2], weights = :fw, weighttype = :fweight,
                                           bins = (2, 2), masspoints = :off),
        "sel_cluster" => () -> binsregselect(BS, :y, :x; vce = :cluster, cluster = :cl),
        "sel_cluster_off" => () -> binsregselect(BS, :y, :x; w = [:z1], vce = :cluster, cluster = :cl,
                                                 masspoints = :off, bins = (1, 1)),
        "sel_massoff" => () -> binsregselect(BS, :y, :x; masspoints = :off),
        "sel_massoff_p2" => () -> binsregselect(BS, :y, :x; w = [:z1, :z2], masspoints = :off, bins = (2, 2)),
        "sel_noadjust" => () -> binsregselect(BS, :y, :x; masspoints = :noadjust, bins = (1, 1)),
        "sel_nolocal" => () -> binsregselect(BS, :y, :x; masspoints = :nolocalcheck),
        "sel_veryfew" => () -> binsregselect(BS, :yd, :xd; masspoints = :veryfew),
        "sel_hc2" => () -> binsregselect(BS, :y, :x; vce = :hc2, masspoints = :off, bins = (1, 1)),
        "sel_hc3" => () -> binsregselect(BS, :y, :x; w = [:z1], vce = :hc3, masspoints = :off),
        "sel_ols" => () -> binsregselect(BS, :y, :x; vce = :ols, masspoints = :off, bins = (2, 1)),
        "sel_pselect" => () -> binsregselect(BS, :y, :x; pselect = [0, 1, 2], nbins = 10),
        "sel_psselect" => () -> binsregselect(BS, :y, :x; w = [:z1], pselect = [1, 2, 3], sselect = [0, 1, 2], nbins = 8),
        "sel_sselect" => () -> binsregselect(BS, :y, :x; sselect = [0, 1], nbins = 12),
        "sel_nbinslist" => () -> binsregselect(BS, :y, :x; nbins = [5, 10, 20, 40]),
        "sel_nbinsrot" => () -> binsregselect(BS, :y, :x; nbinsrot = 8),
        "sel_useeffn" => () -> binsregselect(BS, :y, :x; useeffn = 500),
        "sel_randcut1" => () -> binsregselect(BS, :y, :x; randcut = 1),
        "sel_dfcheck" => () -> binsregselect(BS, :y, :x; dfcheck = (20, 1480)),
        "sel_fw_cluster" => () -> binsregselect(BS, :y, :x; weights = :fw, weighttype = :fweight, vce = :cluster,
                                                cluster = :cl, bins = (1, 1)),
        "sel_pw_cluster" => () -> binsregselect(BS, :y, :x; w = [:z1], weights = :w, weighttype = :pweight,
                                                vce = :cluster, cluster = :cl),
        "sel_mass" => () -> binsregselect(BS, :yd, :xd),
        "sel_mass_p1" => () -> binsregselect(BS, :yd, :xd; bins = (1, 1)),
        "sel_mass_cluster" => () -> binsregselect(BS, :yd, :xd; vce = :cluster, cluster = :cl),
        "sel_rot_pselect" => () -> binsregselect(BS, :y, :x; binsmethod = :rot, pselect = [0, 1, 2], nbins = 10),
        "sel_pselect_deriv" => () -> binsregselect(BS, :y, :x; w = [:z1], deriv = 1, pselect = [1, 2, 3], nbins = 8),
        "sel_pselect_aw" => () -> binsregselect(BS, :y, :x; weights = :w, pselect = [0, 1], nbins = 10),
        "sel_pselect_noupd" => () -> binsregselect(BS, :y, :x; pselect = [0, 1], nbins = 36),
        "sel_rot_es_aw" => () -> binsregselect(BS, :y, :x; w = [:z1], weights = :w, binsmethod = :rot, binspos = :es,
                                               bins = (1, 1)),
        "sel_norotnorm_aw" => () -> binsregselect(BS, :y, :x; weights = :w, norotnorm = true),
        "sel_norotnorm_d1" => () -> binsregselect(BS, :y, :x; deriv = 1, bins = (2, 2), norotnorm = true, binspos = :es),
        "sel_numdist" => () -> binsregselect(BS, :y, :x; numdist = 300, bins = (1, 1)),
        "sel_nbinsT" => () -> binsregselect(BS, :y, :x; nbins = true, bins = (2, 2), vce = :cluster, cluster = :cl),
    ]
    for (spec, f) in specs
        check_select(q(f), BR[spec], spec)
    end

    @testset "sel_norotnorm" begin
        # Without weights or a derivative, binsregselect.ado takes its fast rule-of-thumb path,
        # which is passed the macro `norotnorm' while the option lives in `rotnorm', so it never
        # drops the normal density: Stata's numbers are those of the default. The port drops it.
        check_select(q(() -> binsregselect(BS, :y, :x)), BR["sel_norotnorm"], "sel_norotnorm (Stata)")
        r = q(() -> binsregselect(BS, :y, :x; norotnorm = true))
        @test !isapprox(r.imse_bsq_rot, BR["sel_norotnorm"]["imse_bsq_rot"]; rtol = 1e-3)
    end

    @testset "sel_rot_pselect" begin
        # With binsmethod(rot) no pair has a DPI number of bins, so every pair ties and Stata's
        # pick (pdpi, sdpi) is random; its DPI terms at nbins are those of that pair, which a
        # repeated pselect() reproduces (both copies of the pair tie and either is it).
        d = BR["sel_rot_pselect"]
        p, s = Int(d["pdpi"]), Int(d["sdpi"])
        r = q(() -> binsregselect(BS, :y, :x; binsmethod = :rot, pselect = [p, p], sselect = [s], nbins = 10))
        @test agree(r.imse_bsq_dpi, d["imse_bsq_dpi"], "sel_rot_pselect imse_bsq_dpi")
        @test agree(r.imse_var_dpi, d["imse_var_dpi"], "sel_rot_pselect imse_var_dpi")
    end

    @testset "savegrid" begin
        r = q(() -> binsregselect(BS, :y, :x; w = [:z1], bins = (1, 1), simsgrid = 5, savegrid = true))
        d = BR["sel_savegrid"]
        @test vagree(r.grid.x, column_(d, "sd_x"), "savegrid x")
        @test r.grid.binsreg_isknot == column_(d, "sd_binsreg_isknot")
        @test r.grid.binsreg_bin == column_(d, "sd_binsreg_bin")
        @test all(iszero, r.grid.z1)
    end

    @testset "errors and display" begin
        @test_throws DiscontinuityError binsregselect(BS, :y, :x; bins = (1, 2))
        @test_throws DiscontinuityError binsregselect(BS, :y, :x; vce = :cluster)
        @test_throws DiscontinuityError binsregselect(BS, :y, :x; masspoints = :sometimes)
        @test occursin("IMSE-optimal plug-in choice", sprint(show, q(() -> binsregselect(BS, :y, :x))))
        @test occursin("select degree and smoothness",
                       sprint(show, q(() -> binsregselect(BS, :y, :x; pselect = 0:2, nbins = 10))))
        # The vector method.
        keep = .!ismissing.(BS.y)
        r = q(() -> binsregselect(Float64.(BS.y[keep]), Float64.(BS.x[keep])))
        @test r.nbinsdpi == BR["sel_default"]["nbinsdpi"]
    end
end

# ----------------------------------------------------------------------------------------
# binsreg

# A column of Stata's saved plot data, NaN where missing, padded to n rows.
function sdcolumn(d, name, n)
    v = column_(d, "sd_" * name)
    return [i <= length(v) ? v[i] : NaN for i in 1:n]
end

# The rows of Stata's saved data that belong to an object: those with a bin id.
function sdrows(d, stub)
    binid = column_(d, "sd_" * stub * "_binid")
    return findall(!isnan, binid), length(binid)
end

function check_plotdata(r, d, spec, cvals)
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
        @test vagree(t.x[keep], sx[keep], "$spec $stub x")
        @test t.isknot == col("isknot")
        @test t.binid == col("binid")
        @test t.n == col("n")
        if hasproperty(t, :fit)
            @test vagree(t.fit, col("fit"), "$spec $stub fit")
        elseif stub == "CB"
            # The band is fit -/+ cval se with a simulated cval: compare the centre and the
            # standard error, each side with its own critical value.
            l, rr = col("l"), col("r")
            gidx = hasproperty(t, :group) ? [findfirst(==(g), unique(t.group)) for g in t.group] : ones(Int, length(t.x))
            cj = [r.cval_by[i] for i in gidx]
            cs = [cvals[i] for i in gidx]
            @test vagree((t.l .+ t.r) ./ 2, (l .+ rr) ./ 2, "$spec CB centre")
            @test vagree((t.r .- t.l) ./ cj, (rr .- l) ./ D.macro_number.(cs), "$spec CB width")
        else
            @test vagree(t.l, col("l"), "$spec $stub l")
            @test vagree(t.r, col("r"), "$spec $stub r")
        end
    end
    rows, n = sdrows(d, "")
    rows = findall(!isnan, sdcolumn(d, "binid", length(column_(d, "sd_binid"))))
    @test r.bins.binid == column_(d, "sd_binid")[rows]
    @test vagree(r.bins.left, column_(d, "sd_lef_ep")[rows], "$spec bins left")
    @test vagree(r.bins.right, column_(d, "sd_rig_ep")[rows], "$spec bins right")
    @test r.bins.n == column_(d, "sd_bin_n")[rows]
end

function check_binsreg(r, d, spec)
    @testset "$spec" begin
        for nm in ("N", "level", "dots_p", "dots_s", "line_p", "line_s", "ci_p", "ci_s", "cb_p", "cb_s")
            @test agree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm")
        end
        for nm in ("nbins_by", "Nclust_by", "Ndist_by", "N_by", "imse_var_rot", "imse_bsq_rot",
                   "imse_var_dpi", "imse_bsq_dpi")
            @test vagree(getfield(r, Symbol(nm)), column_(d, nm), "$spec $nm")
        end
        cvals = column_(d, "cval_by")
        @test length(cvals) == length(r.cval_by)
        for (cj, cs) in zip(r.cval_by, cvals)
            @test isnan(cj) == isnan(cs)
            isnan(cs) || @test abs(cj - cs) <= SIMTOL * cs          # simulated: within simulation error
        end
        check_plotdata(r, d, spec, cvals)
    end
end

selected("binsreg") && @testset "binsreg binsreg" begin
    q(f) = quiet(f)
    sims = (nsims = NSIMS,)
    specs = [
        "br_default" => () -> binsreg(BS, :y, :x),
        "br_all" => () -> binsreg(BS, :y, :x; line = true, ci = true, cb = true, polyreg = 2, linegrid = 5,
                                  cbgrid = 5, polyreggrid = 5, sims..., simsseed = 1),
        "br_user" => () -> binsreg(BS, :y, :x; dots = (1, 1), line = (1, 1), ci = (2, 2), cb = (2, 2), nbins = 10,
                                   linegrid = 4, cbgrid = 4, sims..., simsseed = 1),
        "br_w" => () -> binsreg(BS, :y, :x; w = [:z1, :z2], dots = (0, 0), ci = (1, 1), cb = (1, 1), polyreg = 2,
                                polyregcigrid = 3, polyreggrid = 3, nbins = 15, cbgrid = 3, sims..., simsseed = 2),
        "br_w_median" => () -> binsreg(BS, :y, :x; w = [:z1, :z2], at = :median, line = true, ci = true, linegrid = 3),
        "br_w_zero" => () -> binsreg(BS, :y, :x; w = [:z1], at = 0, dots = (1, 1), ci = (2, 2), nbins = 12),
        "br_w_user" => () -> binsreg(BS, :y, :x; w = [:z1, :z2], at = (z1 = 0.3, z2 = 0.6), dots = (1, 1),
                                     line = (1, 1), ci = (2, 1), nbins = 9, linegrid = 3),
        "br_by" => () -> binsreg(BS, :y, :x; by = :g, line = true, ci = true, linegrid = 3),
        "br_by_w" => () -> binsreg(BS, :y, :x; w = [:z1], by = :g, dots = (1, 1), cb = (2, 2), nbins = 8, cbgrid = 3,
                                   sims..., simsseed = 3),
        "br_by_same" => () -> binsreg(BS, :y, :x; by = :g, samebinsby = true, ci = true, polyreg = 1, polyreggrid = 3),
        "br_by_samena" => () -> binsreg(BS, :y, :x; by = :g, samebinsby = true, nbins = 10, dots = (1, 1),
                                        line = (1, 1), linegrid = 3),
        "br_by_string" => () -> binsreg(BS, :y, :x; by = :gs, ci = (1, 1), nbins = 7),
        "br_es" => () -> binsreg(BS, :y, :x; binspos = :es, ci = true, line = true, linegrid = 3),
        "br_es_user" => () -> binsreg(BS, :y, :x; binspos = :es, nbins = 9, dots = (2, 1), ci = (3, 3)),
        "br_userknots" => () -> binsreg(BS, :y, :x; binspos = [-0.5, 0, 0.5], ci = (1, 1), line = (1, 1), linegrid = 3),
        "br_deriv1" => () -> binsreg(BS, :y, :x; deriv = 1, dots = (2, 2), line = (2, 2), ci = (3, 3), cb = (3, 3),
                                     nbins = 8, linegrid = 3, cbgrid = 3, sims..., simsseed = 4),
        "br_deriv1_sel" => () -> binsreg(BS, :y, :x; w = [:z1], deriv = 1, dots = (2, 1), polyreg = 3,
                                         polyregcigrid = 2, polyreggrid = 3),
        "br_aw" => () -> binsreg(BS, :y, :x; weights = :w, ci = true, cb = true, cbgrid = 3, sims..., simsseed = 5),
        "br_aw_w" => () -> binsreg(BS, :y, :x; w = [:z1], weights = :w, dots = (1, 1), ci = (2, 2), nbins = 10,
                                   polyreg = 2, polyregcigrid = 2, polyreggrid = 2),
        "br_pw" => () -> binsreg(BS, :y, :x; weights = :w, weighttype = :pweight, dots = (1, 1), ci = (2, 2), nbins = 10),
        "br_fw" => () -> binsreg(BS, :y, :x; weights = :fw, weighttype = :fweight, ci = true, line = true, linegrid = 3),
        "br_cluster" => () -> binsreg(BS, :y, :x; vce = :cluster, cluster = :cl, ci = true, cb = true, cbgrid = 3,
                                      sims..., simsseed = 6),
        "br_cluster_w" => () -> binsreg(BS, :y, :x; w = [:z2], vce = :cluster, cluster = :cl, dots = (1, 1),
                                        ci = (1, 1), nbins = 10),
        "br_hc2" => () -> binsreg(BS, :y, :x; vce = :hc2, dots = (1, 1), ci = (1, 1), nbins = 10),
        "br_hc3" => () -> binsreg(BS, :y, :x; w = [:z1], vce = :hc3, dots = (0, 0), ci = (1, 1), nbins = 10),
        "br_ols" => () -> binsreg(BS, :y, :x; vce = :ols, ci = true),
        "br_dotsgrid" => () -> binsreg(BS, :y, :x; dotsgrid = (:mean, 3), cigrid = 2, ci = (1, 1), nbins = 8),
        "br_dotsgrid5" => () -> binsreg(BS, :y, :x; w = [:z1], dotsgrid = 5, dots = (1, 0), cigrid = (:mean, 1),
                                        ci = (2, 0), nbins = 6),
        "br_asyvar" => () -> binsreg(BS, :y, :x; w = [:z1], asyvar = true, dots = (0, 0), ci = (1, 1), cb = (1, 1),
                                     nbins = 10, cbgrid = 3, sims..., simsseed = 7),
        "br_asyvar_p0" => () -> binsreg(BS, :y, :x; w = [:z1], asyvar = true, dots = (0, 0), ci = (0, 0), nbins = 10,
                                        cigrid = (:mean, 2)),
        "br_p0_ci" => () -> binsreg(BS, :y, :x; w = [:z1], dots = (0, 0), ci = (0, 0), cb = (0, 0), nbins = 10,
                                    cigrid = 2, cbgrid = 2, sims..., simsseed = 8),
        "br_pselect" => () -> binsreg(BS, :y, :x; pselect = [0, 1, 2], nbins = 10, ci = true, line = true, linegrid = 3),
        "br_rot" => () -> binsreg(BS, :y, :x; binsmethod = :rot, ci = true),
        "br_nbinsrot" => () -> binsreg(BS, :y, :x; binsmethod = :rot, nbinsrot = 10, line = true, linegrid = 3),
        "br_nbinslist" => () -> binsreg(BS, :y, :x; nbins = [5, 10, 20], ci = true),
        "br_mass" => () -> binsreg(BS, :yd, :xd; ci = true, line = true, linegrid = 3),
        "br_veryfew" => () -> binsreg(BS, :yd, :xd; masspoints = :veryfew, ci = true, polyreg = 1, polyreggrid = 2),
        "br_fewobs_mass" => () -> binsreg(BS, :yd, :xd; nbins = 40, ci = true),
        "br_fewobs_clu" => () -> binsreg(BS, :y, :x; w = [:z1], nbins = 40, vce = :cluster, cluster = :cl, ci = true),
        "br_massoff" => () -> binsreg(BS, :y, :x; masspoints = :off, ci = true),
        "br_noadjust" => () -> binsreg(BS, :y, :x; masspoints = :noadjust, ci = true),
        "br_nolocal" => () -> binsreg(BS, :y, :x; masspoints = :nolocalcheck, ci = true),
        "br_level90" => () -> binsreg(BS, :y, :x; level = 90, ci = true, cb = true, cbgrid = 3, sims..., simsseed = 9),
        "br_dotsF" => () -> binsreg(BS, :y, :x; dots = false, line = (1, 1), ci = (2, 2), nbins = 10, linegrid = 3),
        "br_line_s0" => () -> binsreg(BS, :y, :x; dots = (1, 0), line = (1, 0), cb = (2, 0), nbins = 6, linegrid = 2,
                                      cbgrid = 2, sims..., simsseed = 10),
        "br_dfcheck" => () -> binsreg(BS, :y, :x; dfcheck = (20, 1486), nbins = 10, ci = (2, 2), line = (1, 1), linegrid = 2),
        "br_aw_median" => () -> binsreg(BS, :y, :x; w = [:z1], weights = :w, at = :median, dots = (1, 1), ci = (1, 1), nbins = 8),
        "br_aw_hc2" => () -> binsreg(BS, :y, :x; weights = :w, vce = :hc2, dots = (1, 1), ci = (1, 1), nbins = 8),
        "br_aw_hc3" => () -> binsreg(BS, :y, :x; w = [:z1], weights = :w, vce = :hc3, dots = (0, 0), ci = (1, 1), nbins = 8),
        "br_aw_ols" => () -> binsreg(BS, :y, :x; weights = :w, vce = :ols, dots = (1, 1), ci = (1, 1), nbins = 8),
        "br_fw_cluster" => () -> binsreg(BS, :y, :x; weights = :fw, weighttype = :fweight, vce = :cluster, cluster = :cl,
                                         dots = (1, 1), ci = (1, 1), nbins = 8),
        "br_fw_ols" => () -> binsreg(BS, :y, :x; w = [:z1], weights = :fw, weighttype = :fweight, vce = :ols,
                                     dots = (1, 1), ci = (1, 1), nbins = 8),
        "br_fw_hc2" => () -> binsreg(BS, :y, :x; weights = :fw, weighttype = :fweight, vce = :hc2, dots = (1, 1),
                                     ci = (1, 1), nbins = 8),
        "br_pw_cluster" => () -> binsreg(BS, :y, :x; w = [:z2], weights = :w, weighttype = :pweight, vce = :cluster,
                                         cluster = :cl, dots = (1, 1), ci = (1, 1), nbins = 8),
        "br_ci_changed" => () -> binsreg(BS, :y, :x; ci = (0, 0), cb = (0, 0), cbgrid = 2, sims..., simsseed = 11),
        "br_dotsT" => () -> binsreg(BS, :y, :x; dots = true, line = true, nbins = true, linegrid = 2),
        "br_dots21_sel" => () -> binsreg(BS, :y, :x; dots = (2, 1), line = true, ci = true, cb = true, linegrid = 2,
                                         cbgrid = 2, sims..., simsseed = 12),
        "br_P_rot" => () -> binsreg(BS, :y, :x; binsmethod = :rot, pselect = [0, 1, 2], nbins = 10, ci = true,
                                    cb = (1, 1), cbgrid = 2, sims..., simsseed = 13),
        "br_P_ci_user" => () -> binsreg(BS, :y, :x; w = [:z1], pselect = [1, 2], sselect = [0, 1], nbins = 10,
                                        ci = (1, 1), line = true, linegrid = 2),
        "br_P_same" => () -> binsreg(BS, :y, :x; by = :g, samebinsby = true, pselect = [0, 1], nbins = 10, ci = true),
        "br_by_es" => () -> binsreg(BS, :y, :x; by = :g, binspos = :es, line = true, linegrid = 2),
        "br_by_cluster" => () -> binsreg(BS, :y, :x; w = [:z1], by = :g, vce = :cluster, cluster = :cl, ci = true),
        "br_by_same_es" => () -> binsreg(BS, :y, :x; by = :g, samebinsby = true, binspos = :es, dots = (1, 1),
                                         nbins = 8, ci = (2, 2)),
        "br_by_userknots" => () -> binsreg(BS, :y, :x; by = :g, binspos = [-0.5, 0, 0.5], ci = (1, 1)),
        "br_by_aw" => () -> binsreg(BS, :y, :x; w = [:z1], weights = :w, by = :g, dots = (1, 1), ci = (2, 2), nbins = 6,
                                    polyreg = 2, polyregcigrid = 2, polyreggrid = 2),
        "br_deriv_mask" => () -> binsreg(BS, :y, :x; deriv = 1, dots = (1, 1), line = (1, 1), cb = (1, 1), nbins = 8,
                                         linegrid = 2, cbgrid = 2, sims..., simsseed = 14),
        "br_deriv2" => () -> binsreg(BS, :y, :x; w = [:z1], deriv = 2, dots = (2, 2), line = (3, 2), ci = (3, 3),
                                     nbins = 6, linegrid = 2),
        "br_asyvar_deriv" => () -> binsreg(BS, :y, :x; w = [:z1], asyvar = true, deriv = 1, dots = (1, 1), ci = (2, 2),
                                           cb = (2, 2), nbins = 8, cbgrid = 2, sims..., simsseed = 15),
        "br_polyreg0" => () -> binsreg(BS, :y, :x; w = [:z1], polyreg = 0, polyregcigrid = 2, polyreggrid = 2,
                                       dots = (1, 1), nbins = 8),
        "br_dotsgrid0" => () -> binsreg(BS, :y, :x; dotsgrid = 0, line = (1, 1), ci = (1, 1), nbins = 8, linegrid = 2),
        "br_mass_by" => () -> binsreg(BS, :yd, :xd; by = :g, line = true, linegrid = 2),
        "br_veryfew_w" => () -> binsreg(BS, :yd, :xd; w = [:z1], masspoints = :veryfew, ci = true),
        "br_nbinsrot_dpi" => () -> binsreg(BS, :y, :x; nbinsrot = 10, ci = true),
        "br_level99_es" => () -> binsreg(BS, :y, :x; w = [:z2], level = 99, binspos = :es, nbins = 12, ci = (1, 1),
                                         cb = (1, 1), cbgrid = 2, sims..., simsseed = 16),
        "br_hc3_cb" => () -> binsreg(BS, :y, :x; vce = :hc3, dots = (1, 1), cb = (2, 2), nbins = 8, cbgrid = 2,
                                     sims..., simsseed = 17),
    ]
    for (spec, f) in specs
        check_binsreg(q(f), BR[spec], spec)
    end

    @testset "br_by_P" begin
        # With by() and pselect(), binsreg.ado selects each group's degree on the whole sample
        # (passing the group's count of distinct values); the R package, and this port, select
        # it on the group. Stata's numbers follow from binsregselect on the whole sample.
        d = BR["br_by_P"]
        rows, n = sdrows(d, "dots")
        sgroup = sdcolumn(d, "g", n)[rows]
        sfit = sdcolumn(d, "dots_fit", n)[rows]
        r = q(() -> binsreg(BS, :y, :x; by = :g, pselect = [0, 1], nbins = 10))
        for (k, g) in enumerate(sort(unique(BS.g)))
            sub = map(c -> c[BS.g .== g], BS)
            stata = q(() -> binsregselect(BS, :y, :x; pselect = [0, 1], nbins = 10, numdist = d["Ndist_by[$k 1]"]))
            @test agree(stata.imse_bsq_dpi, d["imse_bsq_dpi[$k 1]"], "br_by_P imse")
            @test agree(stata.imse_var_dpi, d["imse_var_dpi[$k 1]"], "br_by_P imse")
            fit = q(() -> binsreg(sub, :y, :x; dots = (stata.pdpi, stata.sdpi), nbins = 10))
            @test vagree(fit.dots.fit, sfit[sgroup .== g], "br_by_P dots")
            own = q(() -> binsregselect(sub, :y, :x; pselect = [0, 1], nbins = 10))
            @test (r.groups[k].dots_p, r.groups[k].dots_s) == (own.pdpi, own.sdpi)
            @test r.groups[k].imse_bsq_dpi == own.imse_bsq_dpi
            same_ = q(() -> binsreg(sub, :y, :x; dots = (own.pdpi, own.sdpi), nbins = 10))
            @test r.groups[k].dots.fit == same_.dots.fit
        end
    end

    @testset "vectors, display and plot" begin
        keep = .!ismissing.(BS.y) .& .!ismissing.(BS.z1)
        y, x, z1 = Float64.(BS.y[keep]), Float64.(BS.x[keep]), Float64.(BS.z1[keep])
        a = q(() -> binsreg(y, x; w = z1, ci = (1, 1), nbins = 10))
        b = q(() -> binsreg(BS, :y, :x; w = [:z1], ci = (1, 1), nbins = 10))
        @test a.ci.l == b.ci.l && a.dots.fit == b.dots.fit
        r = q(() -> binsreg(BS, :y, :x; by = :g, line = true, ci = true, cb = true, polyreg = 1, polyregcigrid = 2, nsims = 200))
        s = sprint(show, r)
        @test occursin("Binscatter plot", s) && occursin("Group: g = 3", s)
        RB = Base.loaded_modules[Base.PkgId(Base.UUID("3cdcf5f2-1ef4-517c-9805-6587b60abb01"), "RecipesBase")]
        series = RB.apply_recipe(Dict{Symbol,Any}(), r)
        @test length(series) == 3 * 6                       # band, dots, line, poly, CI, poly CI per group
        @test series[2].args == (r.groups[1].dots.x, r.groups[1].dots.fit)
        @test_throws DiscontinuityError binsreg(BS, :y, :x; dots = (1, 2))
        @test_throws DiscontinuityError binsreg(BS, :y, :x; binspos = [-2.0, 0.0])
        @test_throws DiscontinuityError binsreg(BS, :y, :x; polyregcigrid = 2)
        # A sample above 5,000 observations selects bins on a random subsample.
        big = q(() -> binsreg(repeat(y, 4) .+ 0.01 .* sin.(1:4length(y)), repeat(x, 4) .+ 1e-7 .* (1:4length(x)); simsseed = 1))
        @test big.nbins_by[1] > 1
    end
end

# ----------------------------------------------------------------------------------------
# binstest and binspwc

# p-values are simulated: within simulation error of Stata's.
simagree(a, b) = (isnan(a) && isnan(b)) || abs(a - b) <= SIMTOL

function check_binstest(r, d, spec)
    @testset "$spec" begin
        for nm in ("N", "Ndist", "Nclust", "nbins", "p", "s", "testshape_p", "testshape_s", "testmodel_p",
                   "testmodel_s", "imse_var_rot", "imse_bsq_rot", "imse_var_dpi", "imse_bsq_dpi", "stat_poly")
            @test agree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm")
        end
        @test agree(r.testpolyp, scalar(d, "testpolyp"))
        @test simagree(r.pval_poly, scalar(d, "pval_poly"))
        for side in ("L", "R", "2")
            @test vagree(getfield(r, Symbol("stat_shape" * side)), column_(d, "stat_shape" * side), "$spec stat_shape$side")
            pv, spv = getfield(r, Symbol("pval_shape" * side)), column_(d, "pval_shape" * side)
            @test length(pv) == length(spv) && all(simagree.(pv, spv))
        end
        sm = fixturematrix(d, "stat_model")                   # (statistic, 3) by fitted column
        @test vagree(r.stat_model, sm === nothing ? Float64[] : sm[:, 1], "$spec stat_model")
        @test all(simagree.(r.pval_model, column_(d, "pval_model")))
    end
end

selected("binsreg") && @testset "binsreg binstest" begin
    q(f) = quiet(f)
    sims = (nsims = NSIMS,)
    # The fitted values binsreg.do saves for testmodelparfit().
    xs = [-1 + (i - 1) / 20 for i in 1:41]
    parfit = (x = xs, binsreg_fit1 = 0.5 .+ 0.8 .* xs, binsreg_fit2 = 0.5 .+ 0.8 .* xs .- 0.3 .* xs .^ 2 .+ 0.4 .* (xs .>= 0))
    specs = [
        "bt_shape" => () -> binstest(BS, :y, :x; testshapel = [0.5, 1], testshaper = [-1], testshape2 = [0.5], sims..., simsseed = 1),
        "bt_poly" => () -> binstest(BS, :y, :x; testmodelpoly = 1, sims..., simsseed = 2),
        "bt_poly_w" => () -> binstest(BS, :y, :x; w = [:z1], testmodelpoly = 2, testshape2 = [0], nbins = 10,
                                      testshape = (2, 2), testmodel = (2, 2), sims..., simsseed = 3),
        "bt_deriv1" => () -> binstest(BS, :y, :x; deriv = 1, testshapel = [0], testmodelpoly = 2, bins = (1, 1),
                                      sims..., simsseed = 4),
        "bt_lp2" => () -> binstest(BS, :y, :x; lp = 2, testshape2 = [0.5], testmodelpoly = 1, sims..., simsseed = 5),
        "bt_cluster" => () -> binstest(BS, :y, :x; vce = :cluster, cluster = :cl, testmodelpoly = 1, testshape2 = [1],
                                       sims..., simsseed = 6),
        "bt_aw" => () -> binstest(BS, :y, :x; weights = :w, testshape2 = [0.5], testmodelpoly = 1, sims..., simsseed = 7),
        "bt_pselect" => () -> binstest(BS, :y, :x; pselect = [0, 1, 2], nbins = 10, testmodelpoly = 1, sims..., simsseed = 8),
        "bt_parfit" => () -> binstest(BS, :y, :x; testmodelparfit = parfit, nbins = 10, testmodel = (2, 2), sims..., simsseed = 9),
        "bt_es" => () -> binstest(BS, :y, :x; binspos = :es, testshape2 = [0], sims..., simsseed = 10),
        "bt_userknots" => () -> binstest(BS, :y, :x; w = [:z2], binspos = [-0.5, 0, 0.5], testshaper = [0],
                                         testmodelpoly = 1, sims..., simsseed = 11),
        "bt_rot" => () -> binstest(BS, :y, :x; binsmethod = :rot, testshapel = [2], sims..., simsseed = 12),
        "bt_testshapeT" => () -> binstest(BS, :y, :x; testshape = true, testshapel = [0], testmodelpoly = 1, nbins = 10,
                                          sims..., simsseed = 13),
        "bt_asyvar" => () -> binstest(BS, :y, :x; w = [:z1], asyvar = true, testshape2 = [0.5], testmodelpoly = 1,
                                      sims..., simsseed = 14),
        "bt_at0" => () -> binstest(BS, :y, :x; w = [:z1], at = 0, testshape2 = [0], testshapel = [1], sims..., simsseed = 15),
        "bt_median_aw" => () -> binstest(BS, :y, :x; w = [:z1], weights = :w, at = :median, testshape2 = [0.5],
                                         sims..., simsseed = 16),
        "bt_rot_P" => () -> binstest(BS, :y, :x; binsmethod = :rot, pselect = [0, 1], nbins = 10, testmodelpoly = 1,
                                     sims..., simsseed = 17),
        "bt_nbinslist" => () -> binstest(BS, :y, :x; nbins = [5, 10, 20], testshape2 = [0.5], sims..., simsseed = 18),
        "bt_deriv_w" => () -> binstest(BS, :y, :x; w = [:z1], deriv = 1, testshape2 = [0], testmodelpoly = 1,
                                       bins = (1, 1), sims..., simsseed = 19),
        "bt_bins21" => () -> binstest(BS, :y, :x; bins = (2, 1), testmodelpoly = 2, testshaper = [0], sims..., simsseed = 20),
        "bt_massoff" => () -> binstest(BS, :y, :x; masspoints = :off, testshape2 = [0.5], sims..., simsseed = 21),
        "bt_mass" => () -> binstest(BS, :yd, :xd; testmodelpoly = 1, testshape2 = [0.5], sims..., simsseed = 22),
        "bt_hc2" => () -> binstest(BS, :y, :x; vce = :hc2, nbins = 10, testshape2 = [0.5], testmodelpoly = 1,
                                   sims..., simsseed = 23),
        "bt_fw" => () -> binstest(BS, :y, :x; weights = :fw, weighttype = :fweight, testmodelpoly = 1, testshape2 = [0.5],
                                  sims..., simsseed = 24),
        "bt_pw" => () -> binstest(BS, :y, :x; w = [:z2], weights = :w, weighttype = :pweight, testshape2 = [0.5],
                                  sims..., simsseed = 25),
        "bt_fewobs" => () -> binstest(BS, :y, :x; dfcheck = (20, 1490), nbins = 10, testshape2 = [0], testmodelpoly = 1,
                                      nsims = 2000, simsseed = 26),
        "bt_lp1" => () -> binstest(BS, :y, :x; lp = 1, testshape2 = [0.5], testmodelpoly = 0, sims..., simsseed = 27),
        "bt_parfit_d1" => () -> binstest(BS, :y, :x; deriv = 1, testmodelparfit = parfit, nbins = 8, testmodel = (2, 2),
                                         sims..., simsseed = 28),
    ]
    for (spec, f) in specs
        check_binstest(q(f), BR[spec], spec)
    end
    @test_throws DiscontinuityError binstest(BS, :y, :x)                         # no test
    @test_throws DiscontinuityError binstest(BS, :y, :x; testshapel = [0], lp = 2)
    @test occursin("Shape Restriction Tests", sprint(show, q(() -> binstest(BS, :y, :x; testshape2 = [0], nsims = 100))))
end

function check_binspwc(r, d, spec)
    @testset "$spec" begin
        for nm in ("N", "p", "s")
            @test agree(getfield(r, Symbol(nm)), scalar(d, nm), "$spec $nm")
        end
        for nm in ("nbins_by", "pwc_plist", "pwc_slist", "Nclust_by", "Ndist_by", "N_by", "imse_var_rot",
                   "imse_bsq_rot", "imse_var_dpi", "imse_bsq_dpi")
            @test vagree(getfield(r, Symbol(nm)), column_(d, nm), "$spec $nm")
        end
        stat = fixturematrix(d, "stat")
        @test r.stat[:, 2:3] == stat[:, 2:3]
        @test vagree(r.stat[:, 1], stat[:, 1], "$spec stat")
        @test all(simagree.(r.pval, vec(fixturematrix(d, "pval"))))
    end
end

selected("binsreg") && @testset "binsreg binspwc" begin
    q(f) = quiet(f)
    sims = (nsims = NSIMS,)
    specs = [
        "pwc_default" => () -> binspwc(BS, :y, :x; by = :g, sims..., simsseed = 1),
        "pwc_w" => () -> binspwc(BS, :y, :x; by = :g, w = [:z1], pwc = (2, 2), bynbins = 8, sims..., simsseed = 2),
        "pwc_l" => () -> binspwc(BS, :y, :x; by = :g, testtype = :l, bynbins = 6, pwc = (1, 1), sims..., simsseed = 3),
        "pwc_r" => () -> binspwc(BS, :y, :x; by = :g, testtype = :r, bynbins = 6, pwc = (1, 1), sims..., simsseed = 4),
        "pwc_lp2" => () -> binspwc(BS, :y, :x; by = :g, lp = 2, bynbins = 6, pwc = (1, 1), sims..., simsseed = 5),
        "pwc_same" => () -> binspwc(BS, :y, :x; by = :g, samebinsby = true, sims..., simsseed = 6),
        "pwc_deriv1" => () -> binspwc(BS, :y, :x; by = :g, deriv = 1, pwc = (2, 2), bynbins = 6, sims..., simsseed = 7),
        "pwc_cluster" => () -> binspwc(BS, :y, :x; by = :g, vce = :cluster, cluster = :cl, sims..., simsseed = 8),
        "pwc_aw" => () -> binspwc(BS, :y, :x; by = :g, weights = :w, sims..., simsseed = 9),
        "pwc_bynbins" => () -> binspwc(BS, :y, :x; by = :g, bynbins = [5, 6, 7], pwc = (1, 1), sims..., simsseed = 10),
        "pwc_es" => () -> binspwc(BS, :y, :x; by = :g, binspos = :es, sims..., simsseed = 11),
        "pwc_string" => () -> binspwc(BS, :y, :x; by = :gs, bynbins = 6, pwc = (1, 1), sims..., simsseed = 12),
        "pwc_asyvar" => () -> binspwc(BS, :y, :x; by = :g, w = [:z1], asyvar = true, bynbins = 6, pwc = (1, 1),
                                      sims..., simsseed = 13),
        "pwc_median" => () -> binspwc(BS, :y, :x; by = :g, w = [:z1], at = :median, bynbins = 6, pwc = (2, 2),
                                      sims..., simsseed = 14),
        "pwc_P_same" => () -> binspwc(BS, :y, :x; by = :g, samebinsby = true, pselect = [0, 1], bynbins = 8,
                                      sims..., simsseed = 16),
        "pwc_bins" => () -> binspwc(BS, :y, :x; by = :g, bins = (1, 1), sims..., simsseed = 17),
        "pwc_userknots" => () -> binspwc(BS, :y, :x; by = :g, binspos = [-0.5, 0, 0.5], pwc = (1, 1), sims..., simsseed = 18),
        "pwc_massoff" => () -> binspwc(BS, :y, :x; by = :g, masspoints = :off, sims..., simsseed = 19),
        "pwc_fw" => () -> binspwc(BS, :y, :x; by = :g, weights = :fw, weighttype = :fweight, bynbins = 6, pwc = (1, 1),
                                  sims..., simsseed = 20),
        "pwc_rot" => () -> binspwc(BS, :y, :x; by = :g, binsmethod = :rot, sims..., simsseed = 21),
        "pwc_deriv_w" => () -> binspwc(BS, :y, :x; by = :g, w = [:z1], deriv = 1, pwc = (2, 2), bynbins = 6,
                                       sims..., simsseed = 22),
        "pwc_mass" => () -> binspwc(BS, :yd, :xd; by = :g, bynbins = 6, pwc = (1, 1), sims..., simsseed = 23),
        "pwc_same_es" => () -> binspwc(BS, :y, :x; by = :g, samebinsby = true, binspos = :es, bynbins = 8, pwc = (1, 1),
                                       sims..., simsseed = 24),
        "pwc_hc2" => () -> binspwc(BS, :y, :x; by = :g, vce = :hc2, bynbins = 6, pwc = (1, 1), sims..., simsseed = 25),
    ]
    for (spec, f) in specs
        check_binspwc(q(f), BR[spec], spec)
    end

    @testset "pwc_P" begin
        # As binsreg.ado, binspwc.ado selects each group's degree on the whole sample (with the
        # group's count of distinct values); the port selects it on the group. Stata's statistics
        # follow from the degree it chose, the same for every group here.
        d = BR["pwc_P"]
        p, s = d["pwc_plist[1 1]"], d["pwc_slist[1 1]"]
        @test all(d["pwc_plist[$k 1]"] == p && d["pwc_slist[$k 1]"] == s for k in 1:3)
        stata = q(() -> binspwc(BS, :y, :x; by = :g, pwc = (Int(p), Int(s)), bynbins = 8, nsims = 10))
        @test vagree(stata.stat[:, 1], fixturematrix(d, "stat")[:, 1], "pwc_P stat")
        for k in 1:3
            sel = q(() -> binsregselect(BS, :y, :x; pselect = [0, 1], nbins = 8, numdist = d["Ndist_by[$k 1]"]))
            @test agree(sel.imse_bsq_dpi, d["imse_bsq_dpi[$k 1]"], "pwc_P imse")
            @test (sel.pdpi + 1, sel.sdpi + 1) == (p, s)
        end
        r = q(() -> binspwc(BS, :y, :x; by = :g, pselect = [0, 1], bynbins = 8, nsims = 10))
        for (k, g) in enumerate(sort(unique(BS.g)))
            own = q(() -> binsregselect(map(c -> c[BS.g .== g], BS), :y, :x; pselect = [0, 1], nbins = 8))
            @test (r.pwc_plist[k], r.pwc_slist[k]) == (own.pdpi + 1, own.sdpi + 1)
        end
    end

    @testset "pwc_lp3" begin
        # binspwc.ado's two-sided Lp statistic leaves out the absolute value: (mean of t^3)^(1/3),
        # missing where the mean is negative (the third pair here, whose p-value Stata then
        # reports as 0). Stata's numbers follow from the port's t-statistics; the port's own
        # statistic takes |t|.
        r = q(() -> binspwc(BS, :y, :x; by = :g, lp = 3, bynbins = 6, pwc = (1, 1), sims..., simsseed = 5))
        d = BR["pwc_lp3"]
        stat = fixturematrix(d, "stat")
        statabs(t) = (m = sum(t .^ 3) / length(t); m < 0 ? NaN : m^(1 / 3))
        @test vagree([statabs(c) for c in eachcol(r.tstat)], stat[:, 1], "pwc_lp3 Stata's statistic")
        @test r.stat[:, 1] ≈ [(sum(abs.(c) .^ 3) / length(c))^(1 / 3) for c in eachcol(r.tstat)]
        @test isnan(stat[3, 1]) && fixturematrix(d, "pval")[3] == 0
        @test all(r.pval .> 0)
    end
    @test_throws DiscontinuityError binspwc(BS, :y, :x; by = :g, testtype = :l, lp = 2)
    @test occursin("Pairwise group comparison", sprint(show, q(() -> binspwc(BS, :y, :x; by = :g, nsims = 100))))
end

# ----------------------------------------------------------------------------------------
# Inputs, options and edge cases (review of 2 December 2026). None of these has a Stata
# fixture: each is checked against the package's own explicit form, against numbers Stata
# printed for the review (quoted in the comments), or against exact arithmetic.

selected("binsreg") && @testset "binsreg clusters" begin
    q(f) = quiet(f)
    # A cluster column asks for cluster-robust inference, as in rdrobust.
    a = q(() -> binsreg(BS, :y, :x; cluster = :cl, nbins = 10, ci = (1, 1)))
    b = q(() -> binsreg(BS, :y, :x; vce = :cluster, cluster = :cl, nbins = 10, ci = (1, 1)))
    c = q(() -> binsreg(BS, :y, :x; nbins = 10, ci = (1, 1)))
    @test a.ci.l == b.ci.l && a.ci.r == b.ci.r && a.Nclust_by == b.Nclust_by
    @test a.ci.l != c.ci.l && all(ismissing, c.Nclust_by)
    # A variance that is not a cluster option is replaced, with a warning.
    @test_logs (:warn, r"not a cluster option") match_mode = :any binsreg(BS, :y, :x; vce = :hc2, cluster = :cl, nbins = 10, ci = (1, 1))
    @test q(() -> binsreg(BS, :y, :x; vce = :hc2, cluster = :cl, nbins = 10, ci = (1, 1))).ci.l == b.ci.l
    @test q(() -> binsreg(BS, :y, :x; vce = :cr1, cluster = :cl, nbins = 10, ci = (1, 1))).ci.l == b.ci.l
    @test_throws DiscontinuityError binsreg(BS, :y, :x; vce = :cluster, nbins = 10)
    # The same rule in the other commands, and in the GLM commands, which run through binsreg.
    s(; kw...) = q(() -> binsregselect(BS, :y, :x; kw...))
    @test s(cluster = :cl).imse_var_dpi == s(vce = :cluster, cluster = :cl).imse_var_dpi != s().imse_var_dpi
    @test s(cluster = :cl).Nclust == 61               # 60 clusters and the missing value, as Stata counts
    t(; kw...) = q(() -> binstest(BS, :y, :x; testmodelpoly = 1, nbins = 10, nsims = 50, simsseed = 1, kw...))
    @test t(cluster = :cl).stat_poly == t(vce = :cluster, cluster = :cl).stat_poly != t().stat_poly
    p(; kw...) = q(() -> binspwc(BS, :y, :x; by = :g, bynbins = 6, pwc = (1, 1), nsims = 50, simsseed = 1, kw...))
    @test p(cluster = :cl).stat == p(vce = :cluster, cluster = :cl).stat != p().stat
    T = merge(BS, (yb = [ismissing(v) ? missing : Float64(v > 0.5) for v in BS.y],))
    l(; kw...) = q(() -> binslogit(T, :yb, :x; nbins = 6, ci = (1, 1), kw...))
    # (The last bin's outcomes are all one: its interval is missing, NaN, in each fit.)
    @test isequal(l(cluster = :cl).ci.l, l(vce = :cluster, cluster = :cl).ci.l) && !isequal(l(cluster = :cl).ci.l, l().ci.l)
    # binsregselect called by another command takes the variance it is given.
    d = D.binsdata(BS, :y, :x; cluster = :cl)
    @test q(() -> D.select_bins(d; vce = :robust)).imse_var_dpi == s().imse_var_dpi
end

selected("binsreg") && @testset "binsreg inputs" begin
    q(f) = quiet(f)
    keep = .!ismissing.(BS.y)
    y, x = Float64.(BS.y[keep]), Float64.(BS.x[keep])
    z1, z2 = BS.z1[keep], Float64.(BS.z2[keep])                 # z1 has missing values
    tab = q(() -> binsreg(BS, :y, :x; w = [:z1, :z2], nbins = 8, ci = (1, 1)))
    # Controls as a vector with missing values, a matrix, and a vector of vectors (also untyped).
    one = q(() -> binsreg(BS, :y, :x; w = :z1, nbins = 8, ci = (1, 1)))
    @test q(() -> binsreg(y, x; w = z1, nbins = 8, ci = (1, 1))).ci.l == one.ci.l
    for w in (hcat(z1, z2), [z1, z2], Any[z1, z2])
        @test q(() -> binsreg(y, x; w, nbins = 8, ci = (1, 1))).ci.l == tab.ci.l
    end
    @test q(() -> binsregselect(y, x; w = [z1, z2])).nbinsdpi == q(() -> binsregselect(BS, :y, :x; w = [:z1, :z2])).nbinsdpi
    @test q(() -> binstest(y, x; w = [z1, z2], testmodelpoly = 1, nbins = 8, nsims = 20, simsseed = 1)).stat_poly ==
          q(() -> binstest(BS, :y, :x; w = [:z1, :z2], testmodelpoly = 1, nbins = 8, nsims = 20, simsseed = 1)).stat_poly
    @test q(() -> binspwc(y, x; by = BS.g[keep], w = [z1, z2], bynbins = 6, pwc = (1, 1), nsims = 20, simsseed = 1)).stat ==
          q(() -> binspwc(BS, :y, :x; by = :g, w = [:z1, :z2], bynbins = 6, pwc = (1, 1), nsims = 20, simsseed = 1)).stat
    # The controls of a vector method are w1, w2, ... in every command.
    @test q(() -> binsreg(y, x; w = [z1, z2], at = (w1 = 0.3, w2 = 0.6), nbins = 8)).dots.fit ==
          q(() -> binsreg(BS, :y, :x; w = [:z1, :z2], at = (z1 = 0.3, z2 = 0.6), nbins = 8)).dots.fit
    @test haskey(q(() -> binsregselect(y, x; w = [z1, z2], savegrid = true)).grid, :w2)
    @test_throws DiscontinuityError binsreg(y, x; w = :z1)
    @test_throws DiscontinuityError binsreg(y, x; w = [z1, z2[2:end]])
    @test_throws DiscontinuityError binsreg(BS, :y, :x; w = [:z1, :z2], at = (z1 = 0.3,), nbins = 8)
    # at: a number sets every control (Stata's at(0) is one such number).
    @test q(() -> binsreg(BS, :y, :x; w = [:z1, :z2], at = 2, nbins = 8)).dots.fit ==
          q(() -> binsreg(BS, :y, :x; w = [:z1, :z2], at = [2, 2], nbins = 8)).dots.fit
    @test q(() -> binsreg(BS, :y, :x; w = [:z1, :z2], at = 0.0, nbins = 8)).dots.fit ==
          q(() -> binsreg(BS, :y, :x; w = [:z1, :z2], at = 0, nbins = 8)).dots.fit
    @test_throws DiscontinuityError binsreg(BS, :y, :x; w = [:z1, :z2], at = [1, 2, 3], nbins = 8)
    # Stata has no infinity: a row with one is dropped like a missing value, in y, x and w,
    # and an infinite cluster or absorbed value is a missing one.
    base = q(() -> binsreg(y[2:end], x[2:end]; w = z2[2:end], ci = true, simsseed = 1))
    for (yy, xx, ww) in (([Inf; y[2:end]], x, z2), (y, [-Inf; x[2:end]], z2), (y, x, [NaN; z2[2:end]]))
        r = q(() -> binsreg(yy, xx; w = ww, ci = true, simsseed = 1))
        @test r.N == base.N && r.nbins_by == base.nbins_by && r.ci.l == base.ci.l
    end
    @test D.clustercodes([1.0, 2.0, 2.0, Inf]) == [1, 2, 2, 0]
    @test D.clustercodes([-Inf, 1.0, NaN, 1.0, missing]) == [0, 1, 0, 1, 0]
    @test D.absorbcodes([3.0, Inf, 3.0, 5.0]) == [1, 0, 1, 2]
    # The sort by x is stable, as `sort x, stable`: tied rows keep their order.
    xt = round.(x; digits = 1)
    d = D.binsdata(y, xt, zeros(length(y), 0), nothing, :aweight, nothing, nothing)
    @test d.y == y[sortperm(xt .+ 0.0; alg = MergeSort)]         # Stata has no -0.0
    # testmodelparfit with missing values: the rows that can be compared are.
    grid = collect(-0.9:0.1:0.9)
    full = (x = grid, binsreg_fit1 = 0.5 .+ 0.8 .* grid)
    part = (x = [missing; grid; 0.0], binsreg_fit1 = [1.0; 0.5 .+ 0.8 .* grid; missing])
    tm(pf) = q(() -> binstest(BS, :y, :x; testmodelparfit = pf, nbins = 10, testmodel = (2, 2), nsims = 20, simsseed = 1))
    @test tm(part).stat_model == tm(full).stat_model
end

selected("binsreg") && @testset "binsreg options" begin
    q(f) = quiet(f)
    # The commands run on concrete options: however the keywords are written (a degree as a
    # number, a tuple or a Bool, a level as 95 or 95.0), one compiled copy of each command.
    instances(f, types) = count(mi -> mi !== nothing && mi.specTypes <: Tuple{typeof(f),types...},
                                collect(Base.specializations(which(f, types))))
    for kw in ((;), (; ci = true), (; ci = (2, 2)), (; ci = 2, nbins = 8), (; nbins = [5, 10], level = 90),
               (; level = 90.0, line = (1, 1), linegrid = Int32(3)), (; dots = false, line = true, at = :mean))
        q(() -> binsreg(BS, :y, :x; kw...))
    end
    @test instances(D.binsreg_data, (D.BinsData, D.LeastSquares, D.BinsOptions)) == 1
    for kw in ((;), (; bins = (1, 1)), (; bins = 1, nbins = [5, 10]), (; nbinsrot = 8), (; nbinsrot = Int32(8), binsmethod = "rot"))
        q(() -> binsregselect(BS, :y, :x; kw...))
    end
    @test instances(D.select_bins, (D.BinsData, D.SelectOptions)) == 1
    for kw in ((; testmodelpoly = 1), (; testshape2 = 0), (; testshape2 = [0.0, 1.0], testshapel = 2, nbins = 8))
        q(() -> binstest(BS, :y, :x; nsims = 20, kw...))
    end
    @test instances(D.binstest_data, (D.BinsData, D.TestOptions)) == 1
    for kw in ((;), (; bynbins = 6, pwc = (1, 1)), (; bynbins = [5, 6, 7], pwc = 1, testtype = "l"))
        q(() -> binspwc(BS, :y, :x; by = :g, nsims = 20, kw...))
    end
    @test instances(D.binspwc_data, (D.BinsData, D.PwcOptions)) == 1
    # The same options, however written.
    o = D.BinsOptions(; ci = (2, 1), nbins = 8, level = 90, binspos = "es", masspoints = "OFF", at = 0)
    @test (o.ci, o.nbins, o.level, o.binspos, o.masspoints, o.at) == ([2, 1], [8], 90.0, :es, :off, 0.0)
    @test D.BinsOptions(; nbins = true).nbins == [0] && D.BinsOptions().nbins === nothing
    # What Stata's syntax rejects.
    @test_throws DiscontinuityError binsreg(BS, :y, :x; binspos = [0.5, 0.0, -0.5])     # numlist, ascending
    @test_throws DiscontinuityError binsreg(BS, :y, :x; nbins = -3)
    @test_throws DiscontinuityError binsreg(BS, :y, :x; dots = (1, -1))
    @test_throws DiscontinuityError binsreg(BS, :y, :x; randcut = 2)
    @test_throws DiscontinuityError binsreg(BS, :y, :x; masspoints = 3)
    @test_throws DiscontinuityError binsreg(BS, :y, :x; linegrid = 2.5)
    @test_throws DiscontinuityError binsreg(BS, :y, :x; samebinsby = 1)
    # A keyword no command takes is the MethodError Julia raises for one.
    @test_throws MethodError binsreg(BS, :y, :x; nosuchoption = 1)
    @test_throws MethodError binsregselect(BS, :y, :x; nosuchoption = 1)
    @test_throws MethodError binstest(BS, :y, :x; testmodelpoly = 1, nosuchoption = 1)
    @test_throws MethodError binspwc(BS, :y, :x; by = :g, nosuchoption = 1)
end

selected("binsreg") && @testset "binsreg edge cases" begin
    q(f) = quiet(f)
    keep = .!ismissing.(BS.y)
    y, x = Float64.(BS.y[keep]), Float64.(BS.x[keep])
    # Empty bins without the check that turns the fits off: Stata stops in Mata (r(3301) for
    # dots of degree 0, r(3200) with a line); the port fails with a message.
    xgap = [v < 0 ? v - 5 : v + 5 for v in x]
    @test_throws DiscontinuityError binsreg(y, xgap; binspos = :es, nbins = 20, masspoints = :off)
    @test_throws DiscontinuityError binsreg(y, xgap; w = x .^ 2, binspos = :es, nbins = 20, masspoints = :nolocalcheck)
    @test_throws DiscontinuityError binsreg(y, xgap; binspos = :es, nbins = 20, masspoints = :off, dots = (1, 1), ci = (2, 2), quiet = true)
    @test_throws DiscontinuityError binstest(y, xgap; binspos = :es, nbins = 20, masspoints = :off, testshape2 = 0, quiet = true)
    @test_throws DiscontinuityError binspwc(y, xgap; by = BS.g[keep], binspos = :es, bynbins = 20, pwc = (1, 1), masspoints = :off, quiet = true)
    # With the check, the fits that need every bin are turned off, as in Stata.
    @test q(() -> binsreg(y, xgap; binspos = :es, nbins = 20)).dots === nothing
    # Simulations need a draw, and a selection a row.
    @test_throws DiscontinuityError binsreg(y, x; nbins = 5, cb = (1, 1), nsims = 0, quiet = true)
    @test_throws DiscontinuityError binstest(y, x; nbins = 5, testshape2 = 0, nsims = 0)
    @test_throws DiscontinuityError binspwc(y, x; by = BS.g[keep], bynbins = 5, pwc = (1, 1), nsims = 0)
    @test_throws DiscontinuityError binsregselect(y, x; randcut = 1e-12)
    # Powers and factorials in doubles, as Mata computes them: J^(2(p + 1)) passes 2^63 at 235
    # bins with a cubic, and 13!^2 does.
    r = q(() -> binsregselect(y, x; bins = (3, 3), nbinsrot = 250))
    @test r.imse_bsq_dpi > 0 && isfinite(r.imse_bsq_dpi) && !ismissing(r.nbinsdpi)
    @test D.imse_b_cons(12, 0) ≈ Float64(1 / (27 * factorial(big(13))^2 * binomial(big(26), 13)^2))
    @test D.imse_b_cons(2, 0) == 1 / 7 / factorial(3)^2 / binomial(6, 3)^2
    @test D.derivfactor(25, 3) == 25 * 24 * 23 && D.derivfactor(4, 0) == 1
end

selected("binsreg") && @testset "binsreg knots" begin
    q(f) = quiet(f)
    # Stata's macro text of a number: 19 significant digits, rounded half up to 16. The pairs
    # are `local k = v` as Stata 19 wrote them; the first of each was rounded down before.
    for (v, text) in ((1.0569853259948645, 1.056985325994865), (1.8053669308021425, 1.805366930802143),
                      (-144.37745198162105, -144.3774519816211), (1476928.0494744475, 1476928.049474448),
                      (-0.31523066424012125, -0.3152306642401213), (1.6705288577069475, 1.670528857706947),
                      (0.38619389128625403, 0.386193891286254), (1.0929020818221575, 1.092902081822158),
                      (-5.5334515912049925e-8, -5.53345159120e-08), (5.875243411932883e17, 5.87524341193e+17))
        @test D.macro_number(v) == text
    end
    # An observation on a knot is in the bin below unless the knot's macro text is smaller.
    k = 0.13968009246685592                     # its text, .1396800924668559, is below it
    @test D.macro_number(k) < k
    @test D.irecode_bins([k], [0.0, 0.05, k, 0.9, 1.0]) == [3]
    # Two bins: binsreg_irecode.ado reads the one inner knot from the matrix, at full precision
    # (Stata: `binsreg y x, nbins(2)` on 2,977 rows put 1,489 and 1,488 in the bins).
    @test D.irecode_bins([k], [0.0, k, 1.0]) == [1]
    # Beyond 249 bins the ado-file works in runs of 248 knots and compares the knot that
    # starts a run (the 249th, the 497th) at full precision too.
    lower = [k * j / 249 for j in 1:248]
    upper = [k + (1 - k) * j / 300 for j in 1:260]
    knots = [0.0; lower; k; upper; 1.0]
    @test D.irecode_bins([k], knots) == [249]
    @test D.irecode_bins([prevfloat(k), nextfloat(k)], knots) == [249, 250]
    k2 = upper[248]                             # the 497th inner knot
    @test D.irecode_bins([k2], knots) == [497]
    k3 = upper[100]                             # an ordinary knot: by its text
    @test D.irecode_bins([k3], knots) == [D.macro_number(k3) < k3 ? 350 : 349]
    # The bins of a fit follow: the median observation of an odd sample is in the first bin.
    keep = .!ismissing.(BS.y)
    y, x = Float64.(BS.y[keep]), Float64.(BS.x[keep])
    n = isodd(length(x)) ? length(x) : length(x) - 1
    @test q(() -> binsreg(y[1:n], x[1:n]; nbins = 2)).bins.n == [(n + 1) ÷ 2, (n - 1) ÷ 2]
end

selected("binsreg") && @testset "binsreg zero standard errors" begin
    q(f) = quiet(f)
    # Two bins of zeros: with vce(robust) and splines of degree 0 their columns have no
    # variance, so the grid points there have a zero standard error and t = x/0. Mata's x/0 is a
    # missing value, which max(), min(), colmax(), colmin() and mean() pass over (mean() drops
    # the row). The port kept those points, so the statistic was NaN or infinite and its
    # p-value 0. Stata 19 (binsreg 2.2) on this sample, 3 December 2026, nsims(20000)
    # simsseed(1); the p-values are simulated, so compared to 0.02.
    n = 1000
    x = [(2i - 1 - n) / n for i in 1:n]
    y = [x[i] < -0.6 ? 0.0 : x[i] + 0.6 * (((i * 7919) % 1000) / 1000 - 0.5) for i in 1:n]
    g = [i % 2 + 1 for i in 1:n]
    y2 = [x[i] < -0.6 ? 0.0 : x[i] + 0.07 * (g[i] - 1) + 0.6 * (((i * 104729) % 997) / 997 - 0.5) for i in 1:n]
    for (kw, name, stat, pval) in (((; testshape = (0, 0), testshapel = 0.85), :shapeL, 2.76847580354975, 0.0207),
                                   ((; testshape = (0, 0), testshaper = -0.45), :shapeR, -2.40512251226899, 0.0647),
                                   ((; testshape = (0, 0), testshape2 = 0.2, lp = 2), :shape2, 24.9315610642369, 0.0),
                                   ((; testmodel = (0, 0), testmodelpoly = 1), :poly, 22.3479326462546, 0.0))
        r = q(() -> binstest(y, x; nbins = 10, vce = :robust, nsims = 20000, simsseed = 1, kw...))
        st, pv = getfield(r, Symbol(:stat_, name)), getfield(r, Symbol(:pval_, name))
        @test only(st) ≈ stat rtol = 1e-9
        @test abs(only(pv) - pval) <= 0.02
    end
    for (kw, stat, pval) in (((;), 2.20734840333858, 0.2037), ((; testtype = :l), 2.20734840333858, 0.1095),
                             ((; testtype = :r), 1.73557753872798, 1.0), ((; lp = 2), 2.06571572864463, 0.0001))
        r = q(() -> binspwc(y2, x; by = g, bynbins = 10, pwc = (0, 0), vce = :robust, nsims = 20000, simsseed = 1, kw...))
        @test r.stat[1, 1] ≈ stat rtol = 1e-9
        @test abs(r.pval[1] - pval) <= 0.02
    end
    # The draws leave such points out: the p-values are those on the grid without them, draw
    # for draw. A grid without points to draw at, or a test without a statistic, has none.
    V = [1.0 0.3 0.0; 0.3 2.0 0.0; 0.0 0.0 0.0]
    X = [rand(Xoshiro(9), 20, 2) zeros(20); zeros(5, 2) ones(5)]
    se = D.predse(X, V)
    @test count(iszero, se) == 5
    stats, sides = [1.5, -1.5, 2.0], [1, 2, 3]
    for lp in (Inf, 2.0)
        pv = D.simulated_pvalues(Xoshiro(4), X, se, V, 500, stats, sides, lp)
        @test all(v -> 0 < v < 1, pv)
        @test pv == D.simulated_pvalues(Xoshiro(4), X[1:20, :], se[1:20], V, 500, stats, sides, lp)
    end
    @test all(isnan, D.simulated_pvalues(Xoshiro(4), X[21:25, :], se[21:25], V, 500, stats, sides, Inf))
    @test isequal(D.simulated_pvalues(Xoshiro(4), X, se, V, 500, [NaN, 1.5], [1, 1], Inf)[1], NaN)
    num = X * D.sqrtcov(V)
    for (tt, lp) in ((:l, Inf), (:r, Inf), (:two, Inf), (:two, 2.0))
        st = tt === :r ? -1.5 : 1.5
        pv = D.pwc_pvalue(Xoshiro(4), num, num, se, se, st, 500, tt, lp)
        @test 0 < pv < 1
        @test pv == D.pwc_pvalue(Xoshiro(4), num[1:20, :], num[1:20, :], se[1:20], se[1:20], st, 500, tt, lp)
    end
    @test isnan(D.pwc_pvalue(Xoshiro(4), num[21:25, :], num[21:25, :], se[21:25], se[21:25], 1.5, 500, :l, Inf))
    # Without points to draw at the draws are still taken, as Mata takes them, so the next
    # simulation (the next group's band) draws what it would have. When the second of three
    # groups had none, the third group's band used to differ from the frozen port's.
    after(f) = (rng = Xoshiro(4); f(rng); rand(rng))
    taken = after(rng -> randn(rng, 3, 500))
    @test after(rng -> D.critical_value(rng, X[21:25, :], se[21:25], V, 500, 0.95)) == taken
    @test after(rng -> D.critical_value(rng, fill(NaN, 5, 3), fill(NaN, 5), fill(NaN, 3, 3), 500, 0.95)) == taken
    @test after(rng -> D.simulated_pvalues(rng, X[21:25, :], se[21:25], V, 500, stats, sides, Inf)) == taken
    @test after(rng -> D.simulated_pvalues(rng, X, se, V, 500, stats, sides, Inf)) == taken
    @test after(rng -> D.pwc_pvalue(rng, num[21:25, :], num[21:25, :], se[21:25], se[21:25], 1.5, 500, :l, Inf)) ==
          after(rng -> randn(rng, 6, 500))
    # The statistics pass over a t that is not finite.
    @test D.shapestat([1.0, NaN, -2.0, Inf], 1, Inf) == 1.0
    @test D.shapestat([1.0, NaN, -2.0, -Inf], 2, Inf) == -2.0
    @test D.shapestat([1.0, NaN, -2.0, Inf], 3, Inf) == 2.0
    @test D.shapestat([1.0, NaN, -2.0], 3, 2.0) == sqrt(2.5)
    @test isnan(D.shapestat([NaN, Inf], 1, Inf))
end
