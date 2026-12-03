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
statistics), `nsims`, `simsgrid`, `simsseed` (or `rng`), `dfcheck`, `masspoints`, `vce` with
`cluster`, `asyvar`, `at`, `weights` and `weighttype`. Only least squares (`estmethod = :reg`) is
ported.
"""
function binstest(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                  w = nothing, weights = nothing, weighttype = :aweight, cluster = nothing, kw...)
    d = binsdata(table, y, x; w, weights, weighttype, cluster)
    return binstest_data(d; kw...)
end

function binstest(y::AbstractVector, x::AbstractVector; w = nothing, weights = nothing,
                  weighttype = :aweight, cluster = nothing, kw...)
    W = asmatrix(w, length(x))
    d = binsdata(y, x, W, weights, weighttype, cluster, nothing; wnames = ["w$j" for j in 1:size(W, 2)])
    return binstest_data(d; kw...)
end

# Shape statistics: side 1 the largest (fit - value) / se, 2 the smallest, 3 the Lp norm of
# its absolute value.
function shapestat(t::AbstractVector{Float64}, side::Int, lp::Float64)
    side == 1 && return maximum(t)
    side == 2 && return minimum(t)
    return isinf(lp) ? maximum(abs, t) : (sum(abs.(t) .^ lp) / length(t))^(1 / lp)
end

lpnorm(lp) = lp === nothing || lp === :inf || (lp isa Real && isinf(lp)) ? Inf : Float64(lp)

function binstest_data(d::BinsData; deriv::Integer = 0, at = nothing, estmethod = :reg,
                       testmodel = nothing, testmodelparfit = nothing, testmodelpoly = nothing,
                       testshape = nothing, testshapel = nothing, testshaper = nothing,
                       testshape2 = nothing, lp = Inf, bins = nothing, nbins = nothing,
                       pselect = nothing, sselect = nothing, binspos = :qs, binsmethod = :dpi,
                       nbinsrot = nothing, randcut = nothing, nsims::Integer = 500,
                       simsgrid::Integer = 20, simsseed = nothing,
                       rng::AbstractRNG = Random.default_rng(), dfcheck = (20, 30),
                       masspoints = :on, vce = :robust, asyvar::Bool = false,
                       numdist = nothing, numclust = nothing, quiet::Bool = false)
    Symbol(estmethod) === :reg || fail("estmethod = :$estmethod is not ported; only :reg is")
    deriv = Int(deriv)
    deriv < 0 && fail("derivative incorrectly specified.")
    vce = vcename(vce)
    clusterON = vce === :cluster
    clusterON && d.cl === nothing && fail("vce = :cluster needs a cluster column")
    pos = binsposname(binspos)
    binsmethod = methodname(binsmethod)
    rng = simrng(simsseed, rng)
    lpv = lpnorm(lp)
    lpv < 1 && fail("lp has to be no less than 1.")

    # Lines 198-333: which of J or (p, s) to select, and the degrees of the tests.
    testshape, testmodel = optspec(testshape), optspec(testmodel)
    testshape === :F && (testshape = nothing)
    testmodel === :F && (testmodel = nothing)
    nbinsv = nbins === true ? [0] : nbins === nothing ? Int[] : intlist(nbins)
    len_nbins = length(nbinsv)
    pos === :user && (nbins !== nothing || pselect !== nothing || sselect !== nothing) &&
        fail("nbins(), pselect() or sselect() incorrectly specified.")
    plist, slist = intlist(pselect), intlist(sselect)
    any(<(deriv), plist) && fail("pselect() must be at least deriv")
    length(plist) == 1 && isempty(slist) && (slist = copy(plist))
    isempty(plist) && length(slist) == 1 && (plist = copy(slist))
    len_p, len_s = length(plist), length(slist)
    bv = bins === nothing ? nothing : optspec(bins)
    binsp, binss = bv === nothing ? (missing, missing) : (pfirst(bv), psecond(bv))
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
    valL, valR, valT = Float64.(collect(something(testshapel, Float64[]))),
                       Float64.(collect(something(testshaper, Float64[]))),
                       Float64.(collect(something(testshape2, Float64[])))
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
    n1, n2 = dfchecks(dfcheck)
    testpolyp = testmodelpoly === nothing ? missing : Int(testmodelpoly)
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
        Ndist = numdist !== nothing && !ismissing(numdist) ? Int(numdist) : ndistinct(d.x)
        eN = min(eN, Ndist)
    end
    Nclust = missing
    if clusterON
        Nclust = numclust !== nothing && !ismissing(numclust) ? Int(numclust) : nclusters(d.cl)
        eN = min(eN, Nclust)
    end

    # Bins (lines 602-779).
    knotlist = Float64[]
    nb = isempty(nbinsv) ? 0 : nbinsv[1]
    if pos === :user
        knotlist = Float64.(collect(binspos))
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
    wval = controlvalues(at, d)
    nw = length(wval)
    wvec = deriv == 0 && !asyvar ? wval : zeros(nw)
    fitsp(p, s) = stata_regress(d.y, hcat(spdes(d.x, kmat, xcat, p, 0, s), d.W), d.wt; vce, cluster = d.cl)
    # Fitted values and standard errors at points of the spline fit, with the controls at
    # wvec, and the standard errors without them that the simulation uses.
    function evaluate(fit, xs, bins_, p, s)
        basis = spdes(xs, kmat, bins_, p, deriv, s)
        Xm = hcat(basis, repeat(wvec', length(xs)))
        ns = size(basis, 2)
        return Xm * fit.b, predse(Xm, fit.V), basis, predse(basis, fit.V[1:ns, 1:ns])
    end

    # Shape restrictions (lines 860-1016).
    stat_shape, pval_shape = Float64[], Float64[]
    shapefit = nothing
    if ntestshape != 0 && !tsha_fewobs
        shapefit = fitsp(tsha_p, tsha_s)
        f, se, basis, sesim = evaluate(shapefit, gx, gb, tsha_p, tsha_s)
        vals = [valL; valR; valT]
        sides = [fill(1, nL); fill(2, nR); fill(3, nT)]
        stat_shape = [shapestat((f .- v) ./ se, side, lpv) for (v, side) in zip(vals, sides)]
        ns = size(basis, 2)
        pval_shape = simulated_pvalues(rng, basis, sesim, shapefit.V[1:ns, 1:ns], nsims, stat_shape, sides, lpv)
    else
        tsha_p = tsha_s = missing
    end

    # Model specification (lines 1018-1340).
    stat_poly, pval_poly = NaN, NaN
    stat_model, pval_model, varls = Float64[], Float64[], String[]
    if (testmodelparfit !== nothing || testmodelpoly !== nothing) && !tmod_fewobs
        modfit = shapefit !== nothing && tmod_p == tsha_p && tmod_s == tsha_s ? shapefit : fitsp(tmod_p, tmod_s)
        if testmodelpoly !== nothing
            f, se, basis, sesim = evaluate(modfit, gx, gb, tmod_p, tmod_s)
            P = testpolyp
            pb = stata_regress(d.y, hcat(powercols(d.x, P), d.W), d.wt; constant = true).b
            adjw = nw > 0 && deriv == 0 ? dot(wval, pb[P+1:P+nw]) : 0.0
            coefs = deriv == 0 ? [pb[P+nw+1]; pb[1:P]] : pb[deriv:P]
            polym = reduce(hcat, [gx .^ (i - deriv) .* (factorial(i) / factorial(i - deriv)) for i in deriv:P]) * coefs .+ adjw
            stat_poly = shapestat((f .- polym) ./ se, 3, lpv)
            ns = size(basis, 2)
            pval_poly = simulated_pvalues(rng, basis, sesim, modfit.V[1:ns, 1:ns], nsims, [stat_poly], [3], lpv)[1]
        end
        if testmodelparfit !== nothing
            names_ = [String(c) for c in Tables.columnnames(Tables.columns(testmodelparfit))]
            varls = [nm for nm in names_ if startswith(nm, "binsreg_fit")]
            xp = Float64.(collect(column(testmodelparfit, d.xname)))
            f, se, basis, sesim = evaluate(modfit, xp, irecode_bins(xp, kmat), tmod_p, tmod_s)
            stat_model = [shapestat((f .- Float64.(collect(column(testmodelparfit, v)))) ./ se, 3, lpv) for v in varls]
            ns = size(basis, 2)
            pval_model = simulated_pvalues(rng, basis, sesim, modfit.V[1:ns, 1:ns], nsims, stat_model,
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
