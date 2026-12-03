# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata file binsreg.ado with
# its helper binsreg_fit and Mata function binsreg_plotmat. GNU General Public License,
# version 3.
#
# binsreg: binned scatter plots with dots, lines, confidence intervals, confidence bands and
# a polynomial fit, by group.

"""
    BinsregGroup

One group's part of a [`Binsreg`](@ref) result: its sample sizes, bins (`knot`, `nbins`), the
critical value of its confidence band (`cval`), its IMSE terms, the degrees used, and its plot
data, each a table (a named tuple of vectors) or `nothing`: `dots`, `line`, `poly`, `polyci`,
`ci`, `cb` and `bins`.
"""
struct BinsregGroup
    value::Any
    N::Float64
    Ndist::MaybeInt
    Nclust::MaybeInt
    nbins::Int
    knot::Vector{Float64}
    cval::Float64
    imse_bsq_rot::Float64
    imse_var_rot::Float64
    imse_bsq_dpi::Float64
    imse_var_dpi::Float64
    dots_p::MaybeInt
    dots_s::MaybeInt
    line_p::MaybeInt
    line_s::MaybeInt
    ci_p::MaybeInt
    ci_s::MaybeInt
    cb_p::MaybeInt
    cb_s::MaybeInt
    polyreg::MaybeInt
    fewobs::Bool
    dots::Union{Nothing,NamedTuple}
    line::Union{Nothing,NamedTuple}
    poly::Union{Nothing,NamedTuple}
    polyci::Union{Nothing,NamedTuple}
    ci::Union{Nothing,NamedTuple}
    cb::Union{Nothing,NamedTuple}
    bins::NamedTuple
end

"""
    Binsreg

What [`binsreg`](@ref) returns. The fields hold what Stata's binsreg leaves in e(): `N`, `level`,
the degrees and smoothness of each object (`dots_p`, `dots_s`, `line_p`, `line_s`, `ci_p`,
`ci_s`, `cb_p`, `cb_s`; `missing` when not used), and by group `cval_by`, `nbins_by`,
`Nclust_by`, `Ndist_by`, `N_by`, `imse_var_rot`, `imse_bsq_rot`, `imse_var_dpi`, `imse_bsq_dpi`.
The plot data that Stata's savedata() writes are in `dots`, `line`, `poly`, `polyci`, `ci`, `cb`
and `bins`, each a table (a named tuple of vectors, with a `group` column when `by` is given)
or `nothing`; `groups` holds the same by group. `plot(result)` draws the binscatter with
Plots.jl.
"""
struct Binsreg
    N::Float64
    level::Float64
    deriv::Int
    dots_p::MaybeInt
    dots_s::MaybeInt
    line_p::MaybeInt
    line_s::MaybeInt
    ci_p::MaybeInt
    ci_s::MaybeInt
    cb_p::MaybeInt
    cb_s::MaybeInt
    cval_by::Vector{Float64}
    nbins_by::Vector{Int}
    Nclust_by::Vector{MaybeInt}
    Ndist_by::Vector{MaybeInt}
    N_by::Vector{Float64}
    imse_var_rot::Vector{Float64}
    imse_bsq_rot::Vector{Float64}
    imse_var_dpi::Vector{Float64}
    imse_bsq_dpi::Vector{Float64}
    groups::Vector{BinsregGroup}
    dots::Union{Nothing,NamedTuple}
    line::Union{Nothing,NamedTuple}
    poly::Union{Nothing,NamedTuple}
    polyci::Union{Nothing,NamedTuple}
    ci::Union{Nothing,NamedTuple}
    cb::Union{Nothing,NamedTuple}
    bins::NamedTuple
    yname::String
    xname::String
    byname::Union{Nothing,String}
    selectmethod::String
    placement::String
    selection::Symbol
    binsp::MaybeInt
    binss::MaybeInt
end

# ----------------------------------------------------------------------------------------
# Options

# dots(), line(), ci(), cb(): Stata's "" (nothing), "T" (true), "F" (false) or a degree and
# smoothness "p s" (an integer or a tuple).
optspec(v) = v === nothing ? nothing : v === true ? :T : v === false ? :F :
             v isa Integer ? [Int(v)] : Int.(collect(v))
isblankT(v) = v === nothing || v === :T
pfirst(v) = v isa Vector ? v[1] : missing
psecond(v) = v isa Vector ? (length(v) > 1 ? v[2] : v[1]) : missing

# dotsgrid() and cigrid(): :mean (the bin means of x, the default), a number of evenly spaced
# points in each bin, or both as (:mean, n).
function gridspec(g)
    g === :mean && return (1, 0)
    g isa Integer && return (0, Int(g))
    g isa Tuple && length(g) == 2 && g[1] === :mean && return (1, Int(g[2]))
    fail("a grid is :mean, a number of points, or (:mean, number)")
end

# ----------------------------------------------------------------------------------------
# Fits

# binsreg_fit: the coefficients and variance of a spline fit of degree p with s smoothness
# constraints, or the bin means of y when Stata takes them instead (p = 0, no controls, dots
# or line, `ymean`), and the bin means of x when the grid has them (`dotsmean`).
function spline_fit(g::BinsData, kmat, xcat, p::Int, s::Int, vce::Symbol; ymean::Bool, dotsmean::Bool)
    nbins = length(kmat) - 1
    ymeanON = size(g.W, 2) == 0 && p == 0 && ymean
    xmean = nothing
    b, V = Float64[], zeros(0, 0)
    if dotsmean || ymeanON
        bins_ = [findall(==(j), xcat) for j in 1:nbins]
        present_ = [j for j in 1:nbins if !isempty(bins_[j])]
        dotsmean && (xmean = (present_, [wmean(g.x[bins_[j]], g.wt[bins_[j]]) for j in present_]))
        ymeanON && (b = [wmean(g.y[bins_[j]], g.wt[bins_[j]]) for j in present_])
    end
    if !ymeanON
        B = spdes(g.x, kmat, xcat, p, 0, s)
        fit = stata_regress(g.y, hcat(B, g.W), g.wt; vce, cluster = g.cl)
        b, V = fit.b, fit.V
    end
    return (b = b, V = V, xmean = xmean)
end

# binsreg_plotmat: the evaluation points (bin means of x and/or a grid) and the fitted values,
# or the bounds fit -/+ cval se, of a spline fit, with the controls at wvec. Rows of inner
# knots are missing where the fit is not continuous there.
function plotmat(fit, cval::Float64, knot, J::Int, p::Int, s::Int, deriv::Int, type::Symbol,
                 ngrid::Int, wvec::Vector{Float64}, avar::Bool, usexmean::Bool)
    nw = length(wvec)
    ns = nseries(p, s, J)
    coef = fit.b
    bmat = coef[1:ns]
    interval = type === :ci || type === :cb
    ex, ek, eb = Float64[], Bool[], Int[]
    if usexmean
        append!(ex, fit.xmean[2]); append!(ek, falses(length(fit.xmean[1]))); append!(eb, fit.xmean[1])
    end
    if ngrid != 0
        gx, gk, gb = grids(knot, ngrid)
        append!(ex, gx); append!(ek, gk); append!(eb, gb)
    end
    wval = nw > 0 && deriv == 0 ? dot(wvec, coef[ns+1:ns+nw]) : 0.0
    if p == 0
        # Constant within bins: the fit of each point's bin (missing at the knots).
        fitv = Float64[]
        usexmean && append!(fitv, bmat)
        ngrid != 0 && append!(fitv, [k ? NaN : bmat[j] for (k, j) in zip(gk, gb)])
        if !interval
            out = fitv .+ wval
        else
            Vf = fit.V
            if avar
                semat = sqrt.(diag(Vf)[1:ns])
            else
                Xm = nw > 0 ? hcat(Matrix{Float64}(I, ns, ns), repeat(wvec', ns)) : Matrix{Float64}(I, ns, ns)
                semat = predse(Xm, Vf)
            end
            se = Float64[]
            usexmean && append!(se, semat)
            ngrid != 0 && append!(se, [k ? NaN : semat[j] for (k, j) in zip(gk, gb)])
            lo = (fitv .+ wval) .- se .* cval
            hi = (fitv .+ wval) .+ se .* cval
        end
    else
        Xm = spdes(ex, knot, eb, p, deriv, s)
        if !interval
            out = Xm * bmat .+ wval
        elseif avar
            v = fit.V[1:ns, 1:ns]
            f, se = Xm * bmat, predse(Xm, v)
            lo, hi = (f .+ wval) .- cval .* se, (f .+ wval) .+ cval .* se
        else
            nw > 0 && (Xm = hcat(Xm, deriv == 0 ? repeat(wvec', size(Xm, 1)) : zeros(size(Xm, 1), nw)))
            f, se = Xm * coef, predse(Xm, fit.V)
            lo, hi = f .- cval .* se, f .+ cval .* se
        end
    end
    if !interval
        (type === :dots || (s == 0 || s - deriv <= 0)) && (out[ek] .= NaN)
        return (x = ex, isknot = ek, binid = eb, fit = out)
    end
    if type === :ci || (s == 0 || s - deriv <= 0)
        lo[ek] .= NaN
        hi[ek] .= NaN
    end
    return (x = ex, isknot = ek, binid = eb, l = lo, r = hi)
end

# ----------------------------------------------------------------------------------------
# binsreg

"""
    binsreg(table, y, x; w = nothing, by = nothing, kw...)
    binsreg(y, x; w = nothing, by = nothing, kw...)

Binscatter estimation with robust inference, as Stata's `binsreg` (binsreg 2.2, Cattaneo,
Crump, Farrell and Feng): the mean of `y` given `x` (or its `deriv`-th derivative) within bins
of `x`, as dots, a line, pointwise confidence intervals and a uniform confidence band from
splines, controlling for `w` and optionally by group.

Keywords are Stata's options. `dots`, `line`, `ci` and `cb` take a degree and smoothness
`(p, s)`, `true` (the default degrees) or `false`; `dotsgrid` and `cigrid` take `:mean`, a
number of points per bin or `(:mean, n)`; `linegrid`, `cbgrid`, `polyreg`, `polyreggrid`,
`polyregcigrid` are numbers. Bins: `nbins` (a number, a vector to choose from, or `nothing` to
select), `binspos` (`:qs`, `:es` or a vector of inner knots), `binsmethod` (`:dpi`, `:rot`),
`nbinsrot`, `pselect`, `sselect`, `samebinsby`, `randcut`, `masspoints`, `dfcheck`. Inference:
`vce` (`:robust`, `:ols`, `:hc2`, `:hc3`, `:cluster` with `cluster`), `level`, `asyvar`,
`nsims`, `simsgrid` and `simsseed` (or `rng`) for the uniform band's critical value, which is
simulated with Julia's random numbers and so differs from Stata's by simulation error. `at`
(`:mean`, `:median`, `0`, or values of `w`) sets the controls; `weights` and `weighttype`
(`:fweight`, `:aweight`, `:pweight`) weight the fits.
"""
function binsreg(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                 w = nothing, by = nothing, weights = nothing, weighttype = :aweight,
                 cluster = nothing, kw...)
    d = binsdata(table, y, x; w, weights, weighttype, cluster, by)
    return binsreg_data(d; kw...)
end

function binsreg(y::AbstractVector, x::AbstractVector; w = nothing, by = nothing, weights = nothing,
                 weighttype = :aweight, cluster = nothing, kw...)
    n = length(x)
    W = asmatrix(w, n)
    wnames = ["w$j" for j in 1:size(W, 2)]
    d = binsdata(y, x, W, weights, weighttype, cluster, by; wnames)
    return binsreg_data(d; kw...)
end

# The values of the controls at which the fits are evaluated (at()).
function controlvalues(at, g::BinsData)
    nw = size(g.W, 2)
    nw == 0 && return Float64[]
    at === :mean && return [wmean(g.W[:, j], g.wt) for j in 1:nw]
    at === :median && return [wmedian(g.W[:, j], g.wt) for j in 1:nw]
    at isa Real && at == 0 && return zeros(nw)
    if at isa NamedTuple || at isa AbstractDict
        return [Float64(at[Symbol(nm)]) for nm in g.wnames]
    end
    v = Float64.(collect(at))
    length(v) == nw || fail("at gives $(length(v)) values for $nw controls")
    return v
end

function binsreg_data(d::BinsData; deriv::Integer = 0, at = nothing,
                      dots = nothing, dotsgrid = :mean, line = nothing, linegrid::Integer = 20,
                      ci = nothing, cigrid = :mean, cb = nothing, cbgrid::Integer = 20,
                      polyreg = nothing, polyreggrid::Integer = 20, polyregcigrid::Integer = 0,
                      nbins = nothing, binspos = :qs, binsmethod = :dpi, nbinsrot = nothing,
                      pselect = nothing, sselect = nothing, samebinsby::Bool = false,
                      randcut = nothing, nsims::Integer = 500, simsgrid::Integer = 20,
                      simsseed = nothing, rng::AbstractRNG = Random.default_rng(),
                      dfcheck = (20, 30), masspoints = :on, vce = :robust, level::Real = 95,
                      asyvar::Bool = false, quiet::Bool = false)
    deriv = Int(deriv)
    vce = vcename(vce)
    clusterON = vce === :cluster
    clusterON && d.cl === nothing && fail("vce = :cluster needs a cluster column")
    pos0 = binsposname(binspos)
    binsmethod = methodname(binsmethod)
    rng = simrng(simsseed, rng)

    # Lines 68-207: degrees, smoothness and which of J or (p, s) to select.
    dots, line, ci, cb = optspec(dots), optspec(line), optspec(ci), optspec(cb)
    dotsgrid_ = gridspec(dotsgrid)
    dots === :F && (dots = nothing; dotsgrid_ = (0, 0))
    line === :F && (line = nothing)
    ci === :F && (ci = nothing)
    cb === :F && (cb = nothing)
    nbinsv = nbins === true ? [0] : nbins === nothing ? Int[] : intlist(nbins)
    len_nbins = length(nbinsv)
    plist = intlist(pselect)
    any(<(deriv), plist) && fail("pselect() must be at least deriv")
    slist = intlist(sselect)
    length(plist) == 1 && isempty(slist) && (slist = copy(plist))
    isempty(plist) && length(slist) == 1 && (plist = copy(slist))
    len_p, len_s = length(plist), length(slist)
    pos0 === :user && (nbins !== nothing || pselect !== nothing || sselect !== nothing) &&
        fail("nbins(), pselect() or sselect() incorrectly specified.")
    selection = :none
    if (nbinsv == [0] || len_nbins > 1 || isempty(nbinsv)) && pos0 !== :user
        selection = :J
        if len_p > 1 || len_s > 1
            fail(isempty(nbinsv) ? "nbins() must be specified for degree/smoothness selection." :
                 "Only one p and one s are allowed to select # of bins.")
        end
        isempty(plist) && (plist = [deriv])
        isempty(slist) && (slist = copy(plist))
        if dots isa Vector
            plist = [dots[1]]
            slist = [psecond(dots)]
        end
        isblankT(dots) && (dots = [plist[1], slist[1]])
        line === :T && (line = [plist[1], slist[1]])
        ci === :T && (ci = [plist[1] + 1, slist[1] + 1])
        cb === :T && (cb = [plist[1] + 1, slist[1] + 1])
        len_p = len_s = 1
    end
    pselectOK = selection !== :J && (isblankT(dots) || line === :T || ci === :T || cb === :T)
    pselectOK && len_nbins == 1 && (len_p > 1 || len_s > 1) && (selection = :P)
    if len_p <= 1 && len_s <= 1 && selection !== :J
        selection = :NA
        if isblankT(dots)
            dots = len_p == 1 && len_s == 1 ? [plist[1], slist[1]] : [deriv, deriv]
        end
        d1, d2 = dots[1], psecond(dots)
        line === :T && (line = len_p == 1 && len_s == 1 ? [plist[1], slist[1]] : [d1, d2])
        ci === :T && (ci = len_p == 1 && len_s == 1 ? [plist[1] + 1, slist[1] + 1] : [d1 + 1, d2 + 1])
        cb === :T && (cb = len_p == 1 && len_s == 1 ? [plist[1] + 1, slist[1] + 1] : [d1 + 1, d2 + 1])
    end
    selection === :none && fail("Degree, smoothness, or # of bins are not correctly specified.")

    # Lines 209-293: the degrees of each object and the grids.
    dots_p, dots_s = pfirst(dots), psecond(dots)
    dotsngrid_mean, dotsngrid = dotsgrid_
    dotsntot = dotsngrid_mean + dotsngrid
    line_p, line_s = pfirst(line), psecond(line)
    linengrid = line === nothing ? 0 : Int(linegrid)
    cingrid_mean, cingrid = gridspec(cigrid)
    cintot = ci === nothing ? 0 : cingrid_mean + cingrid
    ci_p, ci_s = pfirst(ci), psecond(ci)
    cbngrid = cb === nothing ? 0 : Int(cbgrid)
    cb_p, cb_s = pfirst(cb), psecond(cb)
    if selection === :J
        if !ismissing(ci_p) && ci_p <= dots_p
            ci_p = ci_s = dots_p + 1
            warnif(quiet, "Degree for ci() has been changed. It must be greater than the degree for dots().")
        end
        if !ismissing(cb_p) && cb_p <= dots_p
            cb_p = cb_s = dots_p + 1
            warnif(quiet, "Degree for cb() has been changed. It must be greater than the degree for dots().")
        end
    end
    selection === :NA && (ci !== nothing || cb !== nothing) &&
        warnif(quiet, "Confidence intervals/bands are valid when nbins() is much larger than IMSE-optimal choice. Compare your choice with the IMSE-optimal one obtained by binsregselect.")
    polyregngrid = polyreg === nothing ? 0 : Int(polyreggrid)
    polyregcingrid = Int(polyregcigrid)
    mp = masspointflags(masspoints)
    n1, n2 = dfchecks(dfcheck)
    at === nothing && size(d.W, 2) > 0 && (at = :mean)

    deriv < 0 && fail("Derivative incorrectly specified.")
    (dotsngrid < 0 || linengrid < 0 || cingrid < 0 || cbngrid < 0 || simsgrid < 0) &&
        fail("Number of evaluation points incorrectly specified.")
    (level > 100 || level < 0) && fail("Confidence level incorrectly specified.")
    for (nm, pp, ss) in (("dots", dots_p, dots_s), ("line", line_p, line_s), ("CI", ci_p, ci_s), ("CB", cb_p, cb_s))
        ismissing(pp) && continue
        pp < ss && fail("p cannot be smaller than s.")
        pp < deriv && fail("p for $nm cannot be less than deriv.")
    end
    polyreg !== nothing && polyreg < deriv && fail("polyreg() cannot be less than deriv().")
    polyregcingrid != 0 && polyreg === nothing && fail("polyreg() is missing.")

    selectmethod = selection === :NA ? "User-specified" :
        (binsmethod === :dpi ? "IMSE-optimal plug-in choice" : "IMSE-optimal rule-of-thumb choice") *
        (selection === :J ? " (select # of bins)" : selection === :P ? " (select degree and smoothness)" : "")

    # The sample (lines 459-559).
    nsize = nobs_(d)
    xmin, xmax = macro_number(d.x[1]), macro_number(d.x[end])
    Ntotal = wsize(d.wt, nsize)
    bynum = d.by === nothing ? 1 : length(d.bylevels)
    groupsamples = d.by === nothing ? [d] : [subset(d, findall(==(k), d.by)) for k in 1:bynum]

    imse_var_rot = fill(NaN, bynum); imse_bsq_rot = fill(NaN, bynum)
    imse_var_dpi = fill(NaN, bynum); imse_bsq_dpi = fill(NaN, bynum)
    Ndistlist = Vector{MaybeInt}(missing, bynum); Nclustlist = Vector{MaybeInt}(missing, bynum)

    # Knots for every group (lines 594-788).
    knotlistON = false
    fullkmat = Float64[]
    nbins_full = nbinsv
    binsp, binss = missing, missing
    if pos0 === :user
        kn = Float64.(collect(binspos))
        (kn[1] <= xmin || kn[end] >= xmax) && fail("Inner knots specified out of allowed range.")
        knotlistON = true
        nbins_full = [length(kn) + 1]
        fullkmat = [xmin; kn; xmax]
    end
    binsposQ = pos0                         # binspos as the loop sees it (:qs, :es or :user)
    fullfewobs = mp.veryfew
    selectfullON = !fullfewobs && selection !== :NA && (d.by === nothing || samebinsby)
    nbins_sel = missing
    selectopts = (; deriv, binsmethod, nbinsrot, vce, masspoints, dfcheck = (n1, n2), rng, quiet = true)
    # binsregselect on a sample (lines 672-765 for the whole sample, 976-1069 for a group): with
    # J selection, the number of bins it chose; with (p, s) selection, missing, and the degrees
    # of the objects follow the chosen pair. `rows` are the groups whose IMSE terms it gives.
    function selectbins(s::BinsData, rows, pos, Ndist, Nclust, N)
        randcut1k = randcut === nothing && N > 5000 ? macro_number(max(5000 / N, 0.01)) : randcut
        randcut === nothing && N > 5000 &&
            warnif(quiet, "To speed up computation, bin/degree selection uses a subsample of roughly max(5,000, 0.01n) observations if the sample size n>5,000. To use the full sample, set randcut(1).")
        common = (; selectopts..., binspos = pos, numdist = Ndist, numclust = Nclust, randcut = randcut1k)
        if selection === :J
            sel = select_bins(s; common..., bins = (dots_p, dots_s), nbins = isempty(nbins_full) ? nothing : nbins_full)
            nb, rotfill = selected_nbins(sel, binsmethod, quiet)
            fill_imse!(imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, rows, sel, binsmethod, rotfill)
            return nb
        end
        sel = select_bins(s; common..., nbins = nbins_full, pselect = plist, sselect = slist)
        (binsp, binss), rotfill = selected_ps(sel, binsmethod, quiet)
        fill_imse!(imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, rows, sel, binsmethod, rotfill)
        dots_p, dots_s, line_p, line_s, ci_p, ci_s, cb_p, cb_s =
            update_degrees(binsp, binss, dots, line, ci, cb, dots_p, dots_s, line_p, line_s, ci_p, ci_s, cb_p, cb_s, quiet)
        return missing
    end
    if selectfullON
        eN = Float64(nsize)
        Ndist = missing
        if mp.massadj
            Ndist = ndistinct(d.x)
            eN = min(eN, Ndist)
        end
        Nclust = missing
        if clusterON
            Nclust = nclusters(d.cl)
            eN = min(eN, Nclust)
        end
        dotspcheck = ismissing(dots_p) ? 6 : dots_p
        if nbinsrot === nothing && eN <= n1 + dotspcheck + 1 + QROT
            warnif(quiet, "Too small effective sample size for bin selection. # of mass points or clusters used and by() option ignored.")
            groupsamples = [d]
            bynum = 1
            imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi = fill(NaN, 1), fill(NaN, 1), fill(NaN, 1), fill(NaN, 1)
            Ndistlist, Nclustlist = Vector{MaybeInt}(missing, 1), Vector{MaybeInt}(missing, 1)
            fullfewobs = true
            binsposQ = :qs
        else
            nbins_sel = selectbins(d, 1:bynum, pos0, Ndist, Nclust, Ntotal)
        end
    end
    if (selectfullON || (selection === :NA && samebinsby)) && !fullfewobs
        knotlistON = true
        nb = ismissing(nbins_sel) ? nbins_full[1] : nbins_sel
        nbins_full = [nb]
        if binsposQ === :es
            fullkmat = es_knots(xmin, xmax, nb)
        elseif binsposQ === :qs
            fullkmat = nb == 1 ? [xmin, xmax] : [xmin; binsreg_pctile(d.x, d.wt, nb); xmax]
        end
    end
    placement = pos0 === :user ? "User-specified" : binsposQ === :es ? "Evenly-spaced" : "Quantile-spaced"
    pos0 === :user && (selectmethod = "User-specified")

    alpha = macro_number((100 - (100 - level) / 2) / 100)
    zci = macro_number(norminvcdf(alpha))                  # `=invnormal(`alpha')'

    # The loop over groups (lines 881-1985).
    groups = BinsregGroup[]
    for (gi, g) in enumerate(groupsamples)
        n = nobs_(g)
        gxmin, gxmax = macro_number(g.x[1]), macro_number(g.x[end])
        N = wsize(g.wt, n)
        eN = Float64(bynum == 1 ? nsize : n)
        Ndist = missing
        if mp.massadj
            Ndist = ndistinct(g.x)
            eN = min(eN, Ndist)
            Ndistlist[gi] = Ndist
        end
        Nclust = missing
        if clusterON
            Nclust = nclusters(g.cl)
            eN = min(eN, Nclust)
            Nclustlist[gi] = Nclust
        end
        pos = binsposQ === :user ? :user : binsposQ
        fewobs = false
        nbins = isempty(nbins_full) ? 0 : nbins_full[1]
        if selection !== :NA && !knotlistON && !fullfewobs
            dotspcheck = ismissing(dots_p) ? 6 : dots_p
            if nbinsrot === nothing && eN <= n1 + dotspcheck + 1 + QROT
                warnif(quiet, "too small effective sample size for bin selection. # of mass points or clusters used.")
                fewobs = true
                nbins = Int(eN)
                pos = :qs
            else
                # In the (p, s) case binsreg.ado selects on the whole sample here (with this
                # group's counts of distinct values and clusters); the R package, and this
                # port, select on the group.
                chosen = selectbins(g, gi:gi, selection === :J ? pos : binsposQ, Ndist, Nclust, N)
                ismissing(chosen) || (nbins = chosen)
            end
        end
        (selection === :NA || knotlistON) && (nbins = nbins_full[1])
        if fullfewobs
            fewobs = true
            nbins = Int(eN)
        end

        # Lines 1081-1116: is the sample large enough for each object? binsreg.ado never resets
        # these flags, so a group with too few observations turns off the objects of every
        # later group; here each group is judged on its own.
        dots_fewobs = line_fewobs = ci_fewobs = cb_fewobs = false
        if !fewobs
            if (nbins - 1) * (dots_p - dots_s + 1) + dots_p + 1 + n2 >= eN
                fewobs = true
                nbins = Int(eN)
                pos = :qs
                warnif(quiet, "Too small effective sample size for dots. # of mass points or clusters used.")
            end
            if !ismissing(line_p) && (nbins - 1) * (line_p - line_s + 1) + line_p + 1 + n2 >= eN
                line_fewobs = true
                warnif(quiet, "Too small effective sample size for line.")
            end
            if !ismissing(ci_p) && (nbins - 1) * (ci_p - ci_s + 1) + ci_p + 1 + n2 >= eN
                ci_fewobs = true
                warnif(quiet, "Too small effective sample size for CI.")
            end
            if !ismissing(cb_p) && (nbins - 1) * (cb_p - cb_s + 1) + cb_p + 1 + n2 >= eN
                cb_fewobs = true
                warnif(quiet, "Too small effective sample size for CB.")
            end
        end
        polyreg_fewobs = false
        if polyreg !== nothing && polyreg + 1 >= eN
            polyreg_fewobs = true
            warnif(quiet, "Too small effective sample size for polynomial fit.")
        end

        # Knots and bins (lines 1118-1171).
        masspointbins = (fewobs && eN == coalesce(Ndist, -1)) || mp.veryfew
        if knotlistON
            kmat = copy(fullkmat)
            if fewobs && eN != coalesce(Ndist, -1)
                kmat = nbins == 1 ? [gxmin, gxmax] : [gxmin; binsreg_pctile(g.x, g.wt, nbins); gxmax]
            end
        elseif !mp.veryfew && (!fewobs || eN != coalesce(Ndist, -1))
            kmat = pos === :es ? es_knots(gxmin, gxmax, nbins) :
                   nbins == 1 ? [gxmin, gxmax] : [gxmin; binsreg_pctile(g.x, g.wt, nbins); gxmax]
        end
        xcat = Int[]
        if masspointbins
            kmat = uniqsorted(g.x)
            if mp.veryfew
                nbins = length(kmat)
                Ndist = nbins
                eN = Float64(Ndist)
            end
            xcat = [searchsortedfirst(kmat, v) for v in g.x]
        else
            # The first knot is the group's smallest x, also when the knots are shared.
            kmat = [gxmin; uniqsorted(kmat[2:end])]
            if nbins != length(kmat) - 1
                warnif(quiet, "Repeated knots. Some bins dropped.")
                nbins = length(kmat) - 1
            end
            xcat = irecode_bins(g.x, kmat)
        end

        # Empty bins and bins with too few distinct values (lines 1174-1211).
        if !fewobs && mp.localcheck
            uniqmin = 0
            if nbins == length(unique(xcat))
                uniqmin = binsreg_uniq(g.x, xcat, nbins)[1]
            else
                warnif(quiet, "There are empty bins. Specify a smaller number in nbins().")
            end
            for (nm, pp) in (("dots", dots_p), ("line", line_p), ("CI", ci_p), ("CB", cb_p))
                if !ismissing(pp) && uniqmin < pp + 1
                    nm == "dots" && (dots_fewobs = true)
                    nm == "line" && (line_fewobs = true)
                    nm == "CI" && (ci_fewobs = true)
                    nm == "CB" && (cb_fewobs = true)
                    warnif(quiet, "Some bins have too few distinct x-values for $nm.")
                end
            end
        end

        wvec = controlvalues(at, g)
        nw = length(wvec)
        dotsT = lineT = polyT = polyciT = ciT = cbT = nothing
        cval = NaN

        # Few observations: dots(0 0) and ci(0 0) at the mass points or bin midpoints
        # (lines 1292-1397).
        if dotsntot != 0 && fewobs
            warnif(quiet, "dots(0 0) is used.")
            dx = masspointbins ? kmat[1:nbins] : (kmat[1:nbins] .+ kmat[2:nbins+1]) ./ 2
            fit = stata_regress(g.y, hcat(dummies(xcat, nbins), g.W), g.wt; vce, cluster = g.cl)
            b = fit.b[1:nbins] .+ (nw > 0 ? dot(fit.b[nbins+1:nbins+nw], wvec) : 0.0)
            dotsT = (x = dx, isknot = fill(masspointbins, nbins), binid = collect(1:nbins), fit = b)
            if cintot != 0
                warnif(quiet, "ci(0 0) is used.")
                Xm = nw > 0 ? hcat(Matrix{Float64}(I, nbins, nbins), repeat(wvec', nbins)) : Matrix{Float64}(I, nbins, nbins)
                se = predse(Xm, fit.V)
                z = norminvcdf(alpha)
                # Stata leaves CI_x empty here; the points are those of the dots.
                ciT = (x = dx, isknot = fill(masspointbins, nbins), binid = collect(1:nbins),
                       l = b .- se .* z, r = b .+ se .* z)
            end
        end

        dotsON = dotsntot != 0 && !fewobs && !dots_fewobs
        lineON = linengrid != 0 && !line_fewobs && !fewobs
        polyON = polyregngrid != 0 && !polyreg_fewobs
        ciON = cintot != 0 && !ci_fewobs && !fewobs
        cbON = cbngrid != 0 && !cb_fewobs && !fewobs
        same(p1, s1, p2, s2) = !ismissing(p1) && !ismissing(p2) && p1 == p2 && s1 == s2

        # Dots, line, CI and CB, each reusing an earlier fit of the same degree and smoothness.
        dotsfit = linefit = cifit = cbfit = nothing
        if dotsON
            usereg = (same(dots_p, dots_s, ci_p, ci_s) && ciON) || (same(dots_p, dots_s, cb_p, cb_s) && cbON)
            dotsfit = spline_fit(g, kmat, xcat, dots_p, dots_s, vce; ymean = !usereg, dotsmean = dotsngrid_mean != 0)
            dotsT = plotmat(dotsfit, NaN, kmat, nbins, dots_p, dots_s, deriv, :dots, dotsngrid, wvec, asyvar,
                            dotsngrid_mean != 0)
        end
        if lineON
            if same(line_p, line_s, dots_p, dots_s) && dotsfit !== nothing
                linefit = dotsfit
            else
                usereg = (same(line_p, line_s, ci_p, ci_s) && ciON) || (same(line_p, line_s, cb_p, cb_s) && cbON)
                linefit = spline_fit(g, kmat, xcat, line_p, line_s, vce; ymean = !usereg, dotsmean = false)
            end
            lineT = plotmat(linefit, NaN, kmat, nbins, line_p, line_s, deriv, :line, linengrid, wvec, asyvar, false)
        end
        if polyON
            nw > 0 && warnif(quiet, "When additional covariates w are included, the polynomial fit may not always be close to the binscatter fit.")
            polyT, polyciT = polyfit(g, kmat, nbins, polyreg, deriv, polyregngrid, polyregcingrid, wvec, vce, alpha)
        end
        if ciON
            if same(ci_p, ci_s, line_p, line_s) && linefit !== nothing
                cifit = linefit
            elseif same(ci_p, ci_s, dots_p, dots_s) && dotsfit !== nothing
                cifit = dotsfit
            end
            if cifit === nothing || (cingrid_mean != 0 && cifit.xmean === nothing && (dotsfit === nothing || dotsfit.xmean === nothing))
                cifit = spline_fit(g, kmat, xcat, ci_p, ci_s, vce; ymean = false, dotsmean = cingrid_mean != 0)
            elseif cingrid_mean != 0 && cifit.xmean === nothing
                cifit = (b = cifit.b, V = cifit.V, xmean = dotsfit.xmean)
            end
            ciT = plotmat(cifit, zci, kmat, nbins, ci_p, ci_s, deriv, :ci, cingrid, wvec, asyvar, cingrid_mean != 0)
        end
        if cbON
            if nsims < 2000 || simsgrid < 50
                warnif(quiet, "Setting at least nsims(2000) and simsgrid(50) is recommended to obtain the final results.")
            end
            cbfit = same(cb_p, cb_s, ci_p, ci_s) && cifit !== nothing ? cifit :
                    same(cb_p, cb_s, line_p, line_s) && linefit !== nothing ? linefit :
                    same(cb_p, cb_s, dots_p, dots_s) && dotsfit !== nothing ? dotsfit :
                    spline_fit(g, kmat, xcat, cb_p, cb_s, vce; ymean = false, dotsmean = false)
            ns = nseries(cb_p, cb_s, nbins)
            gx, _, gb = grids(kmat, simsgrid)
            basis = spdes(gx, kmat, gb, cb_p, deriv, cb_s)
            V = cbfit.V[1:ns, 1:ns]
            cval = critical_value(rng, basis, predse(basis, V), V, nsims, macro_number(level / 100))
            cbT = plotmat(cbfit, macro_number(cval), kmat, nbins, cb_p, cb_s, deriv, :cb, cbngrid, wvec, asyvar, false)
        end

        # Bins and their counts (lines 1886-1906).
        counts = bincount(g.x, masspointbins ? nothing : xcat, nbins, kmat)
        right = length(kmat) == nbins ? kmat[1:nbins] : kmat[2:end]
        binsT = (binid = collect(1:nbins), left = kmat[1:nbins], right = right, n = counts)
        withn(t) = t === nothing ? nothing : merge(t, (n = counts[t.binid],))

        push!(groups, BinsregGroup(d.by === nothing ? nothing : d.bylevels[gi], N, Ndist, Nclust, nbins, kmat, cval,
            imse_bsq_rot[gi], imse_var_rot[gi], imse_bsq_dpi[gi], imse_var_dpi[gi],
            dots_p, dots_s, line_p, line_s, ci_p, ci_s, cb_p, cb_s,
            polyreg === nothing ? missing : Int(polyreg), fewobs,
            withn(dotsT), withn(lineT), withn(polyT), withn(polyciT), withn(ciT), withn(cbT), binsT))
    end

    stack(f) = stacktables([f(g) for g in groups], [g.value for g in groups], d.by !== nothing)
    return Binsreg(Ntotal, Float64(level), deriv, dots_p, dots_s, line_p, line_s, ci_p, ci_s, cb_p, cb_s,
        [g.cval for g in groups], [g.nbins for g in groups], Nclustlist, Ndistlist, [g.N for g in groups],
        imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, groups,
        stack(g -> g.dots), stack(g -> g.line), stack(g -> g.poly), stack(g -> g.polyci),
        stack(g -> g.ci), stack(g -> g.cb), stack(g -> g.bins),
        d.yname, d.xname, d.by === nothing ? nothing : d.byname, selectmethod, placement, selection,
        binsp, binss)
end

# The number of bins binsregselect chose (ROT if DPI fails), and whether ROT filled in.
function selected_nbins(sel::BinsregSelect, binsmethod::Symbol, quiet::Bool)
    ismissing(sel.nbinsrot_regul) && fail("Bin selection fails.")
    binsmethod === :rot && return sel.nbinsrot_regul, true
    ismissing(sel.nbinsdpi) || return sel.nbinsdpi, false
    warnif(quiet, "DPI selection fails. ROT choice used.")
    return sel.nbinsrot_regul, true
end

# The degree and smoothness binsregselect chose (ROT if DPI fails).
function selected_ps(sel::BinsregSelect, binsmethod::Symbol, quiet::Bool)
    ismissing(sel.prot_regul) && fail("Bin selection fails.")
    binsmethod === :rot && return (sel.prot_regul, sel.srot_regul), true
    ismissing(sel.pdpi) || return (sel.pdpi, sel.sdpi), false
    warnif(quiet, "DPI selection fails. ROT choice used.")
    return (sel.prot_regul, sel.srot_regul), true
end

function fill_imse!(vrot, brot, vdpi, bdpi, rows, sel::BinsregSelect, binsmethod::Symbol, rotfill::Bool)
    if binsmethod === :dpi
        vdpi[rows] .= sel.imse_var_dpi
        bdpi[rows] .= sel.imse_bsq_dpi
    end
    if rotfill
        vrot[rows] .= sel.imse_var_rot
        brot[rows] .= sel.imse_bsq_rot
    end
end

# Lines 735-764: the degrees of each object once p and s are selected.
function update_degrees(binsp, binss, dots, line, ci, cb, dots_p, dots_s, line_p, line_s,
                        ci_p, ci_s, cb_p, cb_s, quiet)
    isblankT(dots) && ((dots_p, dots_s) = (binsp, binss))
    line === :T && ((line_p, line_s) = (binsp, binss))
    if ci isa Vector && ci_p <= binsp
        ci_p = ci_s = binsp + 1
        warnif(quiet, "Degree for ci() has been changed. It must be greater than the IMSE-optimal degree.")
    end
    ci === :T && ((ci_p, ci_s) = (binsp + 1, binss + 1))
    if cb isa Vector && cb_p <= binsp
        cb_p = cb_s = binsp + 1
        warnif(quiet, "Degree for cb() has been changed. It must be greater than the IMSE-optimal degree.")
    end
    cb === :T && ((cb_p, cb_s) = (binsp + 1, binss + 1))
    return dots_p, dots_s, line_p, line_s, ci_p, ci_s, cb_p, cb_s
end

# The global polynomial fit and its confidence interval (lines 1568-1703).
function polyfit(g::BinsData, kmat, nbins, P::Int, deriv::Int, ngrid::Int, cigrid::Int,
                 wvec::Vector{Float64}, vce::Symbol, alpha::Float64)
    nw = length(wvec)
    X = hcat(powercols(g.x, P), g.W)
    fit = stata_regress(g.y, X, g.wt; vce = cigrid != 0 ? vce : :ols, cluster = g.cl, constant = true)
    b = fit.b
    adjw = nw > 0 && deriv == 0 ? dot(wvec, b[P+1:P+nw]) : 0.0
    pb = deriv == 0 ? [b[P+nw+1]; b[1:P]] : b[deriv:P]
    powers(x) = hcat([x .^ (i - deriv) .* (factorial(i) / factorial(i - deriv)) for i in deriv:P]...)
    gx, gk, gb = grids(kmat, ngrid)
    polyT = (x = gx, isknot = gk, binid = gb, fit = powers(gx) * pb .+ adjw)
    cigrid == 0 && return polyT, nothing
    cx, ck, cbin = grids(kmat, cigrid)
    Xm = powers(cx)
    f = Xm * pb .+ adjw
    V = fit.V
    if deriv == 0
        Xm = hcat(Xm[:, 2:end], repeat(wvec', length(cx)), Xm[:, 1])
    else
        V = V[deriv:P, deriv:P]
    end
    se = sqrt.(vec(sum(Xm .* (V * Xm')'; dims = 2)))
    z = norminvcdf(alpha)
    lo, hi = f .- se .* z, f .+ se .* z
    lo[ck] .= NaN
    hi[ck] .= NaN
    return polyT, (x = cx, isknot = ck, binid = cbin, l = lo, r = hi)
end

# x, x^2, ..., x^P as columns.
powercols(x::AbstractVector{Float64}, P::Int) = reduce(hcat, [x .^ i for i in 1:P]; init = zeros(length(x), 0))

# Dummies for bins 1, ..., nbins (`ibn.xcat`).
function dummies(xcat::AbstractVector{Int}, nbins::Int)
    D = zeros(length(xcat), nbins)
    for (r, c) in enumerate(xcat)
        D[r, c] = 1.0
    end
    return D
end

# The groups' tables one under the other, with a group column when there are groups.
function stacktables(tables, values, bygroups::Bool)
    keep = [i for i in eachindex(tables) if tables[i] !== nothing]
    isempty(keep) && return nothing
    names_ = keys(tables[keep[1]])
    cols = [vcat([tables[i][nm] for i in keep]...) for nm in names_]
    t = NamedTuple{names_}(Tuple(cols))
    bygroups || return t
    group = vcat([fill(values[i], length(first(tables[i]))) for i in keep]...)
    return merge((group = group,), t)
end
