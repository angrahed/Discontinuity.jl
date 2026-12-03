# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata file binstest.ado.
# GNU General Public License, version 3.
#
# binstest: tests of shape restrictions (sup or inf of the regression function, or its
# derivative, against a value; equality to a value) and of a parametric model (a global
# polynomial, or fitted values given by the user), with p-values from simulated suprema.

"""
    Binstest

What [`binstest`](@ref) returns, as Stata's e(): `N`, `Ndist`, `Nclust`, `nbins`, `p` and `s` of
the bins, the degrees of the tests (`testshape_p`, `testshape_s`, `testmodel_p`, `testmodel_s`,
`missing` for a test not run), the IMSE terms, and for each test its statistics and p-values:
`stat_shapeL`/`pval_shapeL` (H0: sup mu <= value), `stat_shapeR`/`pval_shapeR` (H0: inf mu >=
value), `stat_shape2`/`pval_shape2` (H0: mu = value), `stat_poly`/`pval_poly` (H0: mu is a
polynomial of degree `testpolyp`) and `stat_model`/`pval_model` (H0: mu equals each fitted
column of `testmodelparfit`). p-values are simulated with Julia's random numbers.
"""
struct Binstest
    N::Float64
    Ndist::MaybeInt
    Nclust::MaybeInt
    nbins::Int
    p::MaybeInt
    s::MaybeInt
    testshape_p::MaybeInt
    testshape_s::MaybeInt
    testmodel_p::MaybeInt
    testmodel_s::MaybeInt
    imse_var_rot::Float64
    imse_bsq_rot::Float64
    imse_var_dpi::Float64
    imse_bsq_dpi::Float64
    testvalueL::Vector{Float64}
    stat_shapeL::Vector{Float64}
    pval_shapeL::Vector{Float64}
    testvalueR::Vector{Float64}
    stat_shapeR::Vector{Float64}
    pval_shapeR::Vector{Float64}
    testvalue2::Vector{Float64}
    stat_shape2::Vector{Float64}
    pval_shape2::Vector{Float64}
    testpolyp::MaybeInt
    stat_poly::Float64
    pval_poly::Float64
    testvarlist::Vector{String}
    stat_model::Vector{Float64}
    pval_model::Vector{Float64}
    lp::Float64
    deriv::Int
    selectmethod::String
    placement::String
end

"""
    binstest(table, y, x; w = nothing, kw...)
    binstest(y, x; w = nothing, kw...)

Hypothesis tests on the binscatter estimate of the mean of `y` given `x` (or its `deriv`-th
derivative), as Stata's `binstest` (binsreg 2.2): shape restrictions `testshapel` (H0: sup mu
<= each value), `testshaper` (H0: inf mu >= each value) and `testshape2` (H0: mu = each value),
and model specification against a polynomial of degree `testmodelpoly` or against fitted
values `testmodelparfit` (a table with a column named like x and columns whose names start
with `binsreg_fit`).

Other keywords are Stata's options: `testshape` and `testmodel` (`(p, s)` of the spline used for
testing, or `true`/`false`), `bins`, `nbins`, `pselect`, `sselect`, `binspos`, `binsmethod`,
`nbinsrot`, `randcut`, `lp` (`Inf` for the sup norm, else the Lp norm of the two-sided
statistics), `nsims`, `simsgrid`, `simsseed` (or `rng`), `dfcheck`, `masspoints`, `vce`,
`asyvar`, `at`, `weights`, `weighttype` and `absorb`, read as [`binsreg`](@ref) reads them: a
`cluster` column asks for cluster-robust inference, and with vectors `w` is a vector, a matrix
or a vector of vectors. Rows of `testmodelparfit` whose x is missing are left out, and a
missing fitted value is left out of its column's statistic. Only least squares (`estmethod =
:reg`) is ported.
"""
function binstest(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                  w = nothing, weights = nothing, weighttype = :aweight, cluster = nothing, absorb = nothing, kw...)
    @nospecialize
    d = binsdata(table, y, x; w, weights, weighttype, cluster, absorb)
    return binstest_data(d; kw...)
end

function binstest(y::AbstractVector, x::AbstractVector; w = nothing, weights = nothing,
                  weighttype = :aweight, cluster = nothing, absorb = nothing, kw...)
    @nospecialize
    d = vectordata(y, x, w, weights, weighttype, cluster, nothing; absorb)
    return binstest_data(d; kw...)
end

# Shape statistics: side 1 the largest (fit - value) / se, 2 the smallest, 3 the Lp norm of
# its absolute value. A t that is not finite (se zero: Mata's x/0, a missing value) is passed
# over, as Mata's max(), min() and mean() pass over missing values (see `drawnpoints`); with
# none left the statistic is NaN.
function shapestat(t::AbstractVector{Float64}, side::Int, lp::Float64)
    all(isfinite, t) || (t = filter(isfinite, t))
    isempty(t) && return NaN
    side == 1 && return maximum(t)
    side == 2 && return minimum(t)
    return isinf(lp) ? maximum(abs, t) : (sum(abs.(t) .^ lp) / length(t))^(1 / lp)
end

lpnorm(lp) = lp === nothing || lp === :inf || (lp isa Real && isinf(lp)) ? Inf : Float64(lp)

# binstest's options, each in one concrete form (see BinsOptions in fit.jl): the constructor
# reads them without compiling for their types, and the tests run on the result.
struct TestOptions
    deriv::Int
    at::AtSpec
    testmodel::PSpec
    testmodelparfit::Any                    # a table, read where it is used
    testmodelpoly::Union{Nothing,Int}
    testshape::PSpec
    testshapel::Vector{Float64}
    testshaper::Vector{Float64}
    testshape2::Vector{Float64}
    lp::Float64
    bins::PSpec
    nbins::Union{Nothing,Vector{Int}}
    pselect::Union{Nothing,Vector{Int}}
    sselect::Union{Nothing,Vector{Int}}
    binspos::Symbol
    knots::Vector{Float64}
    binsmethod::Symbol
    nbinsrot::Union{Nothing,Int}
    randcut::Union{Nothing,Float64}
    nsims::Int
    simsgrid::Int
    rng::AbstractRNG
    dfcheck::Tuple{Int,Int}
    masspoints::Symbol
    vce::Union{Nothing,Symbol}
    asyvar::Bool
    numdist::Union{Nothing,Int}
    numclust::Union{Nothing,Int}
    quiet::Bool
end

# The values a shape test is run against: none, one number or several.
function testvalues(v, what::String)
    v === nothing && return Float64[]
    out = try
        v isa Real ? [Float64(v)] : Float64[Float64(a) for a in v]
    catch
        fail("$what takes numbers")
    end
    all(isfinite, out) || fail("$what takes finite numbers")
    return out
end

const TEST_KEYWORDS = (deriv = 0, at = nothing, estmethod = :reg, testmodel = nothing, testmodelparfit = nothing,
                       testmodelpoly = nothing, testshape = nothing, testshapel = nothing, testshaper = nothing,
                       testshape2 = nothing, lp = Inf, bins = nothing, nbins = nothing, pselect = nothing,
                       sselect = nothing, binspos = :qs, binsmethod = :dpi, nbinsrot = nothing, randcut = nothing,
                       nsims = 500, simsgrid = 20, simsseed = nothing, rng = nothing, dfcheck = (20, 30),
                       masspoints = :on, vce = nothing, asyvar = false, numdist = nothing, numclust = nothing,
                       quiet = false)

TestOptions(; kw...) = TestOptions(values(kw))
function TestOptions(@nospecialize(kw::NamedTuple))
    k = keywords(TestOptions, kw, TEST_KEYWORDS)
    estmethod = k[:estmethod]
    optname(estmethod, "estmethod") === :reg || fail("estmethod = :$estmethod is not ported; only :reg is")
    deriv, nsims, simsgrid = wholekeyword(k, :deriv), wholekeyword(k, :nsims), wholekeyword(k, :simsgrid)
    deriv < 0 && fail("derivative incorrectly specified.")
    lpv = lpnorm(k[:lp])
    lpv < 1 && fail("lp has to be no less than 1.")
    nsims < 1 && fail("nsims() must be at least 1: the p-values are simulated.")
    simsgrid < 0 && fail("simsgrid() incorrectly specified.")
    pos = binsposname(k[:binspos])
    nbins, vce = k[:nbins], k[:vce]
    return TestOptions(deriv, atoption(k[:at]), psoption(k[:testmodel], "testmodel()"), k[:testmodelparfit],
                       intornothing(k[:testmodelpoly], "testmodelpoly()"), psoption(k[:testshape], "testshape()"),
                       testvalues(k[:testshapel], "testshapel()"), testvalues(k[:testshaper], "testshaper()"),
                       testvalues(k[:testshape2], "testshape2()"), lpv, psoption(k[:bins], "bins()"),
                       nbins === nothing ? nothing : nbins isa Bool ? [0] : intoption(nbins, "nbins()"),
                       intoption(k[:pselect], "pselect()"), intoption(k[:sselect], "sselect()"), pos,
                       pos === :user ? userknots(k[:binspos]) : Float64[], methodname(k[:binsmethod]),
                       intornothing(k[:nbinsrot], "nbinsrot()"), randcutoption(k[:randcut]), nsims, simsgrid,
                       rngkeyword(k), dfchecks(k[:dfcheck]), masspointname(k[:masspoints]),
                       vce === nothing ? nothing : optname(vce, "vce"), flagkeyword(k, :asyvar),
                       countoption(k[:numdist], "numdist()"), countoption(k[:numclust], "numclust()"),
                       flagkeyword(k, :quiet))
end

binstest_data(d::BinsData; kw...) = binstest_data(d, TestOptions(values(kw)))

function binstest_data(d::BinsData, o::TestOptions)
    (; deriv, testmodelparfit, testmodelpoly, binsmethod, nbinsrot, randcut, nsims, simsgrid, rng, masspoints,
     asyvar, numdist, numclust, quiet) = o
    # One rule for clusters: a cluster column asks for cluster-robust inference (clustervce).
    vce = vcename(clustervce(o.vce === nothing ? nothing : vcename(o.vce), d.cl !== nothing, :robust; quiet))
    clusterON = vce === :cluster
    clusterON && d.cl === nothing && fail("vce = :cluster needs a cluster column")
    pos = o.binspos
    lpv = o.lp
    at = o.at

    # Lines 198-333: which of J or (p, s) to select, and the degrees of the tests.
    testshape, testmodel = o.testshape, o.testmodel
    testshape === :F && (testshape = nothing)
    testmodel === :F && (testmodel = nothing)
    nbinsv = o.nbins === nothing ? Int[] : o.nbins
    len_nbins = length(nbinsv)
    pos === :user && (o.nbins !== nothing || o.pselect !== nothing || o.sselect !== nothing) &&
        fail("nbins(), pselect() or sselect() incorrectly specified.")
    plist = o.pselect === nothing ? Int[] : copy(o.pselect)
    slist = o.sselect === nothing ? Int[] : copy(o.sselect)
    any(<(deriv), plist) && fail("pselect() must be at least deriv")
    length(plist) == 1 && isempty(slist) && (slist = copy(plist))
    isempty(plist) && length(slist) == 1 && (plist = copy(slist))
    len_p, len_s = length(plist), length(slist)
    bins = o.bins
    binsp, binss = bins === nothing ? (missing, missing) : (pfirst(bins), psecond(bins))
    bins !== nothing && !(isempty(nbinsv) || nbinsv == [0]) && len_nbins <= 1 &&
        fail("nbins() or bins() is incorrectly specified.")
    selection = :none
    if (bins !== nothing || nbinsv == [0] || len_nbins > 1 || isempty(nbinsv)) && pos !== :user
        selection = :J
        (len_p > 1 || len_s > 1) && fail(isempty(nbinsv) ? "nbins() must be specified for degree/smoothness selection." :
                                         "Only one p and one s are allowed to select # of bins.")
        isempty(plist) && (plist = [deriv])
        isempty(slist) && (slist = copy(plist))
        bins === nothing && ((binsp, binss) = (plist[1], slist[1]))
        len_p = len_s = 1
        isblankT(testshape) && (testshape = [binsp + 1, binss + 1])
        isblankT(testmodel) && (testmodel = [binsp + 1, binss + 1])
    end
    pselectOK = selection !== :J && (isblankT(testshape) || isblankT(testmodel))
    pselectOK && len_nbins == 1 && (len_p > 1 || len_s > 1) && (selection = :P)
    if len_p <= 1 && len_s <= 1 && selection !== :J
        selection = :NA
        dflt = bins !== nothing ? [binsp + 1, binss + 1] :
               len_p == 1 && len_s == 1 ? [plist[1] + 1, slist[1] + 1] : [deriv + 1, deriv + 1]
        testshape === nothing && (testshape = dflt)
        testmodel === nothing && (testmodel = dflt)
    end
    selection === :none && fail("Degree, smoothness, or # of bins are not correctly specified.")
    tsha_p, tsha_s = pfirst(testshape), psecond(testshape)
    tmod_p, tmod_s = pfirst(testmodel), psecond(testmodel)
    valL, valR, valT = o.testshapel, o.testshaper, o.testshape2
    nL, nR, nT = length(valL), length(valR), length(valT)
    ntestshape = nL + nR + nT
    !isinf(lpv) && (nL > 0 || nR > 0) && fail("Sup norm lp(inf) has to be used for testing one-sided shape restrictions.")
    if selection === :J
        if !ismissing(tsha_p) && tsha_p <= binsp
            tsha_p = tsha_s = binsp + 1
            warnif(quiet, "Degree for testshape() has been changed. It must be greater than the degree for bin selection.")
        end
        if !ismissing(tmod_p) && tmod_p <= binsp
            tmod_p = tmod_s = binsp + 1
            warnif(quiet, "Degree for testmodel() has been changed. It must be greater than the degree for bin selection.")
        end
    end
    selection === :NA && warnif(quiet, "Testing procedures are valid when nbins() is much larger than the IMSE-optimal choice. Compare your choice with the IMSE-optimal one obtained by binsregselect.")
    mp = masspointflags(masspoints)
    mp.veryfew && fail("veryfew() not allowed for testing.")
    n1, n2 = o.dfcheck
    testpolyp = testmodelpoly === nothing ? missing : testmodelpoly
    testmodelparfit === nothing && ntestshape == 0 && testmodelpoly === nothing && fail("No tests specified.")
    lt(a, b) = !ismissing(a) && (ismissing(b) || a < b)          # Stata's a < b, missing largest
    (lt(tsha_p, tsha_s) || lt(tmod_p, tmod_s) || lt(binsp, binss)) && fail("p cannot be smaller than s.")
    (!ismissing(tsha_p) && !ismissing(binsp) && tsha_p <= binsp) && warnif(quiet, "p for testing <= p for bins() not suggested.")
    (!ismissing(tmod_p) && !ismissing(binsp) && tmod_p <= binsp) && warnif(quiet, "p for testing <= p for bins() not suggested.")
    (lt(tsha_p, deriv) || lt(tmod_p, deriv)) && fail("p for test cannot be smaller than deriv.")
    !ismissing(testpolyp) && testpolyp < deriv && fail("Degree of polynomial model cannot be smaller than deriv.")
    (nsims < 2000 || simsgrid < 50) && warnif(quiet, "Setting at least nsims(2000) and simsgrid(50) is recommended to obtain the final results.")
    at === nothing && size(d.W, 2) > 0 && (at = :mean)

    # The sample (lines 496-600).
    n = nobs_(d)
    xmin, xmax = macro_number(d.x[1]), macro_number(d.x[end])
    N = wsize(d.wt, n)
    eN = Float64(n)
    Ndist = missing
    if mp.massadj
        Ndist = numdist !== nothing ? numdist : ndistinct(d.x)
        eN = min(eN, Ndist)
    end
    Nclust = missing
    if clusterON
        Nclust = numclust !== nothing ? numclust : nclusters(d.cl)
        eN = min(eN, Nclust)
    end

    # Bins (lines 602-779).
    knotlist = Float64[]
    nb = isempty(nbinsv) ? 0 : nbinsv[1]
    if pos === :user
        knotlist = o.knots
        (knotlist[1] < xmin || knotlist[end] > xmax) && fail("Inner knots specified out of allowed range.")
        nb = length(knotlist) + 1
    end
    imse = (rot = (NaN, NaN), dpi = (NaN, NaN))
    if selection !== :NA
        binspcheck = ismissing(binsp) ? 6 : binsp
        nbinsrot === nothing && eN <= n1 + binspcheck + 1 + QROT && fail("Too few observations for bin selection.")
        randcut1k = randcut === nothing && N > 5000 ? macro_number(max(5000 / N, 0.01)) : randcut
        randcut === nothing && N > 5000 && warnif(quiet, "To speed up computation, bin/degree selection uses a subsample of roughly max(5000, 0.01n) observations if n>5000. To use the full sample, set randcut(1).")
        selopts = (; deriv, binsmethod, binspos = pos, nbinsrot, vce, masspoints, dfcheck = (n1, n2),
                   numdist = Ndist, numclust = Nclust, randcut = randcut1k, rng, quiet = true)
        if selection === :J
            sel = select_bins(d; selopts..., bins = (binsp, binss), nbins = isempty(nbinsv) ? nothing : nbinsv)
            nb, rotfill = selected_nbins(sel, binsmethod, quiet)
        else
            sel = select_bins(d; selopts..., nbins = nbinsv, pselect = plist, sselect = slist)
            (binsp, binss), rotfill = selected_ps(sel, binsmethod, quiet)
            if isblankT(testshape)
                tsha_p, tsha_s = binsp + 1, binss + 1
            elseif tsha_p <= binsp
                tsha_p = tsha_s = binsp + 1
                warnif(quiet, "Degree for testshape() has been changed. It must be greater than the IMSE-optimal degree.")
            end
            if isblankT(testmodel)
                tmod_p, tmod_s = binsp + 1, binss + 1
            elseif tmod_p <= binsp
                tmod_p = tmod_s = binsp + 1
                warnif(quiet, "Degree for testmodel() has been changed. It must be greater than the IMSE-optimal degree.")
            end
        end
        imse = (rot = rotfill ? (sel.imse_var_rot, sel.imse_bsq_rot) : (NaN, NaN),
                dpi = binsmethod === :dpi ? (sel.imse_var_dpi, sel.imse_bsq_dpi) : (NaN, NaN))
    end
    toofew(pp, ss) = ismissing(pp) || (nb - 1) * (pp - ss + 1) + pp + 1 + n2 >= eN
    tsha_fewobs = toofew(tsha_p, tsha_s)
    tsha_fewobs && warnif(quiet, "Too small effective sample size for testing shape.")
    tmod_fewobs = toofew(tmod_p, tmod_s)
    tmod_fewobs && warnif(quiet, "Too small effective sample size for testing models.")
    kmat = pos === :es ? es_knots(xmin, xmax, nb) :
           pos === :user ? [xmin; knotlist; xmax] :
           nb == 1 ? [xmin, xmax] : [xmin; binsreg_pctile(d.x, d.wt, nb); xmax]
    kmat = uniqknots(kmat)
    xcat = irecode_bins(d.x, kmat)
    if nb != length(kmat) - 1
        warnif(quiet, "Repeated knots. Some bins dropped.")
        nb = length(kmat) - 1
    end
    # Without the check below a test on a fit with an empty bin would compare 0 with 0 there.
    !mp.localcheck && emptybins(xcat, nb) && fail(EMPTYBINS)
    if mp.localcheck
        uniqmin = 0
        if nb == length(unique(xcat))
            uniqmin = binsreg_uniq(d.x, xcat, nb)[1]
        else
            warnif(quiet, "There are empty bins. Specify a smaller number in nbins().")
        end
        if ntestshape != 0 && (ismissing(tsha_p) || uniqmin < tsha_p + 1)
            tsha_fewobs = true
            warnif(quiet, "Some bins have too few distinct x-values for testing.")
        end
        if (testmodelparfit !== nothing || testmodelpoly !== nothing) && (ismissing(tmod_p) || uniqmin < tmod_p + 1)
            tmod_fewobs = true
            warnif(quiet, "Some bins have too few distinct x-values for testing.")
        end
    end

    gx, _, gb = grids(kmat, simsgrid)
    isempty(gx) && fail("simsgrid(0) leaves no evaluation point when there is one bin.")
    wval = controlvalues(at, d)
    nw = length(wval)
    wvec = deriv == 0 && !asyvar ? wval : zeros(nw)
    fitsp(p, s) = fitregression(d, LocalDesign(Spline(kmat, p, s), d.x, xcat, 0, d.W), vce)
    hd = d.absorb !== nothing
    # Fitted values and standard errors at points of the spline fit, with the controls at
    # wvec; and the basis, standard errors and variance the simulation uses, without the
    # controls. With absorb() reghdfe's constant joins both (for the level, not a derivative).
    function evaluate(fit, xs, bins_, p, s)
        basis = spdes(xs, kmat, bins_, p, deriv, s)
        ns = size(basis, 2)
        Xm = hcat(basis, repeat(wvec', length(xs)))
        Vs = fit.V[1:ns, 1:ns]
        if hd
            one_ = fill(deriv == 0 ? 1.0 : 0.0, length(xs))
            Xm = hcat(Xm, one_)
            basis = hcat(basis, one_)
            Vs = [Vs fit.V[1:ns, end]; fit.V[end:end, 1:ns] fit.V[end, end]]
        end
        return Xm * fit.b, predse(Xm, fit.V), basis, predse(basis, Vs), Vs
    end

    # Shape restrictions (lines 860-1016).
    stat_shape, pval_shape = Float64[], Float64[]
    shapefit = nothing
    if ntestshape != 0 && !tsha_fewobs
        shapefit = fitsp(tsha_p, tsha_s)
        f, se, basis, sesim, Vs = evaluate(shapefit, gx, gb, tsha_p, tsha_s)
        vals = [valL; valR; valT]
        sides = [fill(1, nL); fill(2, nR); fill(3, nT)]
        stat_shape = [shapestat((f .- v) ./ se, side, lpv) for (v, side) in zip(vals, sides)]
        pval_shape = simulated_pvalues(rng, basis, sesim, Vs, nsims, stat_shape, sides, lpv)
    else
        tsha_p = tsha_s = missing
    end

    # Model specification (lines 1018-1340).
    stat_poly, pval_poly = NaN, NaN
    stat_model, pval_model, varls = Float64[], Float64[], String[]
    if (testmodelparfit !== nothing || testmodelpoly !== nothing) && !tmod_fewobs
        modfit = shapefit !== nothing && tmod_p == tsha_p && tmod_s == tsha_s ? shapefit : fitsp(tmod_p, tmod_s)
        if testmodelpoly !== nothing
            f, se, basis, sesim, Vs = evaluate(modfit, gx, gb, tmod_p, tmod_s)
            P = testpolyp
            pb = fitregression(d, LocalDesign(nothing, d.x, Int[], 0, hcat(powercols(d.x, P), d.W); constant = !hd), :ols).b
            adjw = nw > 0 && deriv == 0 ? dot(wval, pb[P+1:P+nw]) : 0.0
            coefs = deriv == 0 ? [pb[P+nw+1]; pb[1:P]] : pb[deriv:P]
            polym = reduce(hcat, [gx .^ (i - deriv) .* derivfactor(i, deriv) for i in deriv:P]) * coefs .+ adjw
            stat_poly = shapestat((f .- polym) ./ se, 3, lpv)
            pval_poly = simulated_pvalues(rng, basis, sesim, Vs, nsims, [stat_poly], [3], lpv)[1]
        end
        if testmodelparfit !== nothing
            names_ = [String(c) for c in Tables.columnnames(Tables.columns(testmodelparfit))]
            varls = [nm for nm in names_ if startswith(nm, "binsreg_fit")]
            isempty(varls) && fail("testmodelparfit has no column whose name starts with binsreg_fit")
            # Points with a missing x cannot be placed; a fitted value that is missing is left
            # out of its column's statistic (Mata's max() skips missing values).
            xcol = column(testmodelparfit, d.xname)
            rows = findall(present, xcol)
            isempty(rows) && fail("testmodelparfit has no value of $(d.xname)")
            xp = Float64[xcol[i] for i in rows]
            f, se, basis, sesim, Vs = evaluate(modfit, xp, irecode_bins(xp, kmat), tmod_p, tmod_s)
            stat_model = map(varls) do v
                col = column(testmodelparfit, v)
                keep = [k for (k, i) in enumerate(rows) if present(col[i])]
                isempty(keep) && fail("testmodelparfit's column $v has no value")
                shapestat([(f[k] - Float64(col[rows[k]])) / se[k] for k in keep], 3, lpv)
            end
            pval_model = simulated_pvalues(rng, basis, sesim, Vs, nsims, stat_model,
                                           fill(3, length(varls)), lpv)
        end
    else
        tmod_p = tmod_s = testpolyp = missing          # Stata leaves e(testpolyp) unset too
    end

    selectmethod, placement = if pos === :user || selection === :NA
        "User-specified", "User-specified"
    else
        (binsmethod === :dpi ? "IMSE-optimal plug-in choice" : "IMSE-optimal rule-of-thumb choice") *
        (selection === :J ? " (select # of bins)" : " (select degree and smoothness)"),
        pos === :es ? "Evenly-spaced" : "Quantile-spaced"
    end
    return Binstest(N, Ndist, Nclust, nb, binsp, binss, tsha_p, tsha_s, tmod_p, tmod_s,
        imse.rot[1], imse.rot[2], imse.dpi[1], imse.dpi[2],
        valL, stat_shape[1:min(nL, end)], pval_shape[1:min(nL, end)],
        valR, stat_shape[nL+1:min(nL + nR, end)], pval_shape[nL+1:min(nL + nR, end)],
        valT, stat_shape[nL+nR+1:end], pval_shape[nL+nR+1:end],
        testpolyp, stat_poly, pval_poly, varls, stat_model, pval_model, lpv, deriv, selectmethod, placement)
end
