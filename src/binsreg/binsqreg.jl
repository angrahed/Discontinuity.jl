# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata file binsqreg.ado with its
# helper binsqreg_fit and Mata function binsqreg_plotmat. GNU General Public License, version 3.
#
# binsqreg: binned quantile regression, binsreg's dots, line, confidence intervals, confidence
# band and polynomial fit for a conditional quantile of y. The option logic, the bins and their
# selection are binsreg's (binsqreg.ado is a copy of binsreg.ado there, and calls binsregselect,
# which fits least squares); the fits are quantile regressions (qreg.jl).

"""
    Binsqreg

What [`binsqreg`](@ref) returns. The fields hold what Stata's binsqreg leaves in e(): `N`, `level`,
the degrees and smoothness of each object (`dots_p`, `dots_s`, `line_p`, `line_s`, `ci_p`,
`ci_s`, `cb_p`, `cb_s`; `missing` when not used), and by group `cval_by`, `nbins_by`,
`Nclust_by`, `Ndist_by`, `N_by`, `imse_var_rot`, `imse_bsq_rot`, `imse_var_dpi`, `imse_bsq_dpi`,
with the `quantile` and the variance estimator `vce`. The plot data that Stata's savedata()
writes are in `dots`, `line`, `poly`, `polyci`, `ci`, `cb` and `bins`, each a table (a named
tuple of vectors, with a `group` column when `by` is given) or `nothing`; `groups` holds the same
by group ([`BinsregGroup`](@ref)). `plot(result)` draws the binscatter with Plots.jl.
"""
struct Binsqreg
    N::Float64
    quantile::Float64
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
    vce::Symbol
end

# ----------------------------------------------------------------------------------------
# Options

# How qreg (or bsqreg) fits: the quantile, the variance and its density estimator.
struct QROptions
    tau::Float64
    vce::Symbol            # :iid, :robust or :bootstrap
    denmethod::Symbol
    kernel::Symbol
    bwidth::Symbol
    reps::Int
end

# vce(): :robust (the default), :iid, :bootstrap, or :cluster, which binsqreg replaces by
# :robust (its clusters still count towards the effective sample size).
function qvcename(v)
    s = Symbol(lowercase(String(v)))
    s in (:robust, :r) && return :robust
    s === :iid && return :iid
    s in (:boot, :bootstrap) && return :bootstrap
    s in (:cl, :clu, :clus, :clust, :cluste, :cluster) && return :cluster
    fail("vce = :$v is not one of :robust, :iid, :bootstrap and :cluster")
end

# ----------------------------------------------------------------------------------------
# Fits

# qreg (or bsqreg) of y on a design with a constant: the coefficients, zero for an omitted
# column, and their variance (empty when not needed: dots and lines use no variance).
function bq_regress(g::BinsData, L::LocalDesign, o::QROptions, rng::AbstractRNG; needV::Bool = true, nbasis::Int = 0)
    n = length(g.y)
    if !needV
        w = qr_weights(g.wt, n)
        kept = qr_kept(L, hasweights(g.wt) ? w : nothing)
        return qr_coef(g.y, L, w, macro_number(o.tau), kept)[1], zeros(0, 0)
    end
    f = qreg_fit(g.y, L, g.wt, o.tau; vce = o.vce, denmethod = o.denmethod, kernel = o.kernel,
                 bwidth = o.bwidth, reps = o.reps, rng)
    # binsreg_checkdrop with qreg: the constant makes one basis function redundant, so Stata
    # warns only when more than one is dropped.
    count(j -> f.b[j] == 0 && f.V[j, j] == 0, 1:nbasis) > 1 && @warn "Some basis functions are dropped."
    return f.b, f.V
end

# The bin quantiles of y binsqreg_fit takes when the fit is constant within bins without
# controls: Mata's binsreg_cquantile on data sorted by x without weights, else `collapse (p#)`,
# whose percentile is a whole number, round(100 tau). Stata's rounding is followed where it
# changes nothing (tau a whole percent); otherwise tau itself is used.
function binquantiles(g::BinsData, bins_, present_, tau::Float64, collapse::Bool)
    out = Float64[]
    tau = macro_number(tau)
    pct = 100 * tau
    whole = abs(pct - round(pct)) < 1e-8
    for j in present_
        rows = bins_[j]
        if !collapse
            push!(out, mataquantile(g.y[rows], tau))
        else
            o = sortperm(view(g.y, rows))
            ys = g.y[rows][o]
            ws = hasweights(g.wt) ? g.wt.w[rows][o] : nothing
            W = ws === nothing ? Float64(length(ys)) : sum(ws)
            push!(out, cumpctile(ys, ws, whole ? W * round(pct) / 100 : W * tau))
        end
    end
    return out
end

# binsqreg_fit: a spline fit of degree p with s smoothness constraints and a constant, or the
# bin quantiles of y (p = 0, no controls, dots or line, `ymean`), and the bin means of x when the
# grid has them (`dotsmean`).
function qspline_fit(g::BinsData, kmat, xcat, p::Int, s::Int, o::QROptions, rng::AbstractRNG, collapse::Bool;
                     ymean::Bool, dotsmean::Bool, needV::Bool)
    nbins = length(kmat) - 1
    ymeanON = size(g.W, 2) == 0 && p == 0 && ymean
    xmean = nothing
    b, V = Float64[], zeros(0, 0)
    bins_ = binranges(xcat, nbins)
    present_ = [j for j in 1:nbins if !isempty(bins_[j])]
    dotsmean && (xmean = (present_, [wmean(view(g.x, bins_[j]), g.wt[bins_[j]]) for j in present_]))
    if ymeanON
        q = binquantiles(g, bins_, present_, o.tau, collapse)
        b = fill(NaN, nbins)
        b[present_] = q
    else
        L = LocalDesign(Spline(kmat, p, s), g.x, xcat, 0, g.W; constant = true)
        b, V = bq_regress(g, L, o, rng; needV, nbasis = nseries(p, s, nbins))
    end
    return (b = b, V = V, xmean = xmean, ymean = ymeanON)
end

# binsqreg_plotmat: the evaluation points (bin means of x and/or a grid) and the fitted values,
# or the bounds fit -/+ cval se, with the controls at wvec and the constant. Rows of inner knots
# are missing where the fit is not continuous there.
function qplotmat(fit, cval::Float64, knot, J::Int, p::Int, s::Int, deriv::Int, type::Symbol,
                  ngrid::Int, wvec::Vector{Float64}, avar::Bool, usexmean::Bool)
    ns = nseries(p, s, J)
    ex, ek, eb = Float64[], Bool[], Int[]
    if usexmean
        append!(ex, fit.xmean[2]); append!(ek, falses(length(fit.xmean[1]))); append!(eb, fit.xmean[1])
    end
    if ngrid != 0
        gx, gk, gb = grids(knot, ngrid)
        append!(ex, gx); append!(ek, gk); append!(eb, gb)
    end
    interval = type === :ci || type === :cb
    m = length(ex)
    if fit.ymean
        # The bin quantiles at the bin means, then each bin's quantile at its grid points.
        out = Float64[]
        usexmean && append!(out, fit.b[fit.xmean[1]])
        ngrid != 0 && append!(out, [k ? NaN : fit.b[j] for (k, j) in zip(gk, gb)])
    else
        b = fit.b
        Xm = spdes(ex, knot, eb, p, deriv, s)
        level = repeat([wvec; 1.0]', m)                 # the controls at wvec and the constant
        if !interval
            out = deriv == 0 ? hcat(Xm, level) * b : Xm * b[1:ns]
        else
            V = fit.V
            if deriv == 0
                X2 = hcat(Xm, level)
                f = X2 * b
                if avar
                    v = [V[1:ns, 1:ns] V[1:ns, end]; V[end:end, 1:ns] V[end, end]]
                    se = predse(hcat(Xm, ones(m)), v)
                else
                    se = predse(X2, V)
                end
            else
                f, se = Xm * b[1:ns], predse(Xm, V[1:ns, 1:ns])
            end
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

# The global polynomial fit and its confidence interval by quantile regression (lines 1588-1725).
function qpolyfit(g::BinsData, kmat, P::Int, deriv::Int, ngrid::Int, cigrid::Int, wvec::Vector{Float64},
                  o::QROptions, rng::AbstractRNG, alpha::Float64)
    nw = length(wvec)
    X = hcat(powercols(g.x, P), g.W)
    b, V = bq_regress(g, LocalDesign(nothing, g.x, Int[], 0, X; constant = true), o, rng; needV = cigrid != 0)
    adjw = nw > 0 && deriv == 0 ? dot(wvec, b[P+1:P+nw]) : 0.0
    pb = deriv == 0 ? [b[P+nw+1]; b[1:P]] : b[deriv:P]
    powers(x) = reduce(hcat, [x .^ (i - deriv) .* derivfactor(i, deriv) for i in deriv:P])
    gx, gk, gb = grids(kmat, ngrid)
    polyT = (x = gx, isknot = gk, binid = gb, fit = powers(gx) * pb .+ adjw)
    cigrid == 0 && return polyT, nothing
    cx, ck, cbin = grids(kmat, cigrid)
    Xm = powers(cx)
    f = Xm * pb .+ adjw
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

# ----------------------------------------------------------------------------------------
# binsqreg

"""
    binsqreg(table, y, x; quantile = 0.5, w = nothing, by = nothing, kw...)
    binsqreg(y, x; quantile = 0.5, w = nothing, by = nothing, kw...)

Binned quantile regression with robust inference, as Stata's `binsqreg` (binsreg 2.2, Cattaneo,
Crump, Farrell and Feng): the `quantile`-th conditional quantile of `y` given `x` (or its
`deriv`-th derivative) within bins of `x`, as dots, a line, pointwise confidence intervals and a
uniform confidence band from splines fit by quantile regression, controlling for `w` and
optionally by group.

The keywords are [`binsreg`](@ref)'s, with these differences, as in Stata. `vce` is `:robust` (the
default), `:iid` or `:bootstrap` (bsqreg, with `reps` samples, 20 by default, drawn with
`simsseed` or `rng`); `:cluster` is replaced by `:robust` with a warning, but its clusters still
count towards the effective sample size. A `cluster` column given without `vce` counts as
`vce = :cluster`, and another `vce` given with one is replaced by `:cluster` with a warning, as
in the rest of the package. The density of the errors behind the robust and iid
variances is estimated as qreg's `vce(, denmethod bwidth)`: `denmethod` is `:fitted` (the
default), `:residual` (iid only) or `:kernel`, with `kernel` one of `:epanechnikov` (the default),
`:epan2`, `:biweight`, `:cosine`, `:gaussian`, `:parzen`, `:rectangle` and `:triangle`; `bwidth`
is `:hsheather` (the default), `:bofinger` or `:chamberlain`. Weights are frequency or sampling
weights (`weighttype = :fweight` or `:pweight`, the default), not analytic weights. The bins are
selected by binsregselect (least squares), with `vce = :ols` when `vce = :iid` and `:robust`
otherwise.

When a fit's solution is not unique (a bin whose size times the quantile is a whole number, or
a discrete outcome), Stata's simplex and this port each report an optimal vertex, which need not
be the same one.
"""
function binsqreg(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                  w = nothing, by = nothing, weights = nothing, weighttype = :pweight, cluster = nothing, kw...)
    @nospecialize
    weights === nothing || qweightkind(weighttype)
    d = binsdata(table, y, x; w, weights, weighttype, cluster, by)
    return binsqreg_data(d; kw...)
end

function binsqreg(y::AbstractVector, x::AbstractVector; w = nothing, by = nothing, weights = nothing,
                  weighttype = :pweight, cluster = nothing, kw...)
    @nospecialize
    weights === nothing || qweightkind(weighttype)
    d = vectordata(y, x, w, weights, weighttype, cluster, by)
    return binsqreg_data(d; kw...)
end

function qweightkind(t)
    k = weightkind(t)
    k === :aweight && fail("binsqreg takes frequency or sampling weights (weighttype = :fweight or :pweight)")
    return k
end

# binsqreg's own keywords; the others are binsreg's (BinsOptions), vce among them.
const QREG_KEYWORDS = (quantile = 0.5, denmethod = :fitted, kernel = :epanechnikov, bwidth = :hsheather, reps = 20)

# The keywords read once into concrete options, without compiling for their types (as
# binsreg_data reads them), so that the command is compiled once however they are written.
binsqreg_data(d::BinsData; kw...) = binsqreg_data(d, binsqreg_options(values(kw))...)

function binsqreg_options(@nospecialize(kw::NamedTuple))
    own = Dict{Symbol,Any}(pairs(QREG_KEYWORDS))
    rest = Pair{Symbol,Any}[]
    for (k, v) in pairs(kw)
        haskey(own, k) ? (own[k] = v) : push!(rest, k => v)
    end
    o = BinsOptions((; rest...))
    quantile = own[:quantile]
    (quantile isa Real && 0 < quantile < 1) || fail("quantile() must lie strictly between 0 and 1")
    return o, Float64(quantile), qr_denmethod(own[:denmethod]), qr_kernelname(own[:kernel]),
           qr_bwidthname(own[:bwidth]), wholekeyword(own, :reps)
end

function binsqreg_data(d::BinsData, o::BinsOptions, quantile::Float64, denmethod::Symbol, kernel::Symbol,
                       bwidth::Symbol, reps::Int)
    (; deriv, binsmethod, nbinsrot, samebinsby, randcut, nsims, simsgrid, rng, masspoints, level, asyvar, quiet,
     polyreg) = o
    # A cluster column asks for cluster-robust inference, as in the rest of the package
    # (clustervce): without a vce it counts as vce = :cluster, and another vce given with it is
    # replaced by :cluster with a warning. binsqreg.ado then replaces :cluster by :robust, the
    # clusters still counting towards the effective sample size.
    vce = clustervce(o.vce === nothing ? nothing : qvcename(o.vce), d.cl !== nothing, :robust; quiet)
    clusterON = vce === :cluster
    if clusterON
        d.cl === nothing && fail("vce = :cluster needs a cluster column")
        warnif(quiet, "vce(cluster) not allowed. vce(robust) used instead.")
        vce = :robust
    end
    vce === :bootstrap && hasweights(d.wt) && fail("Weights not allowed for bootstrapping.")
    vce === :iid && d.wt.kind === :pweight && fail("vce(iid) is not possible with pweighted data; pweights imply robust")
    vce === :robust && denmethod === :residual && fail("vce(robust, residual) is invalid")
    reps < 2 && vce === :bootstrap && fail("reps($reps) must be greater than 1")
    qopts = QROptions(quantile, vce, denmethod, kernel, bwidth, reps)
    # binsqreg.ado computes vce(ols) for the selection when vce(iid) and vce(robust) otherwise,
    # but passes its own vce() on instead; regress rejects vce(iid), which errors when the DPI
    # selector does not cluster on mass points. The selection here takes the intended estimator.
    vce_select = vce === :iid ? :ols : :robust
    pos0 = o.binspos

    # Lines 97-480 of binsqreg.ado, which are binsreg.ado's 68-293: the degrees, smoothness and
    # grids of each object, which of J or (p, s) to select, and the checks.
    (; dots, line, ci, cb, selection, plist, slist, nbinsv, dots_p, dots_s, line_p, line_s, ci_p, ci_s,
     cb_p, cb_s, dotsngrid_mean, dotsngrid, dotsntot, linengrid, cingrid_mean, cingrid, cintot, cbngrid,
     polyregngrid, polyregcingrid, mp, n1, n2, at, selectmethod) = binsplan(o, size(d.W, 2))

    # binsqreg_fit takes bin quantiles from Mata on data it sorted (lines 536-543), else from
    # `collapse` (with weights, or when it did not sort: masspoints(off) without binspos(qs)).
    collapse = hasweights(d.wt) || (masspoints === :off && pos0 !== :qs)

    # The sample (lines 483-584).
    nsize = nobs_(d)
    xmin, xmax = macro_number(d.x[1]), macro_number(d.x[end])
    Ntotal = wsize(d.wt, nsize)
    bynum = d.by === nothing ? 1 : length(d.bylevels)
    groupsamples = d.by === nothing ? [d] : [subset(d, findall(==(k), d.by)) for k in 1:bynum]

    imse_var_rot = fill(NaN, bynum); imse_bsq_rot = fill(NaN, bynum)
    imse_var_dpi = fill(NaN, bynum); imse_bsq_dpi = fill(NaN, bynum)
    Ndistlist = Vector{MaybeInt}(missing, bynum); Nclustlist = Vector{MaybeInt}(missing, bynum)

    # Knots for every group (lines 619-813).
    knotlistON = false
    fullkmat = Float64[]
    nbins_full = nbinsv
    binsp, binss = missing, missing
    if pos0 === :user
        kn = o.knots
        (kn[1] <= xmin || kn[end] >= xmax) && fail("Inner knots specified out of allowed range.")
        knotlistON = true
        nbins_full = [length(kn) + 1]
        fullkmat = [xmin; kn; xmax]
    end
    binsposQ = pos0
    fullfewobs = mp.veryfew
    selectfullON = !fullfewobs && selection !== :NA && (d.by === nothing || samebinsby)
    nbins_sel = missing
    selectopts = (; deriv, binsmethod, nbinsrot, vce = vce_select, masspoints, dfcheck = (n1, n2), rng, quiet = true)
    # binsregselect on a sample (lines 705-792 for the whole sample, 1004-1092 for a group), as
    # in binsreg.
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

    # The loop over groups (lines 905-1996).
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
        pos = binsposQ
        fewobs = false
        nbins = isempty(nbins_full) ? 0 : nbins_full[1]
        if selection !== :NA && !knotlistON && !fullfewobs
            dotspcheck = ismissing(dots_p) ? 6 : dots_p
            if nbinsrot === nothing && eN <= n1 + dotspcheck + 1 + QROT
                warnif(quiet, "Too small effective sample size for bin selection. # of mass points or clusters used.")
                fewobs = true
                nbins = Int(eN)
                pos = :qs
            else
                # In the (p, s) case binsqreg.ado, as binsreg.ado, selects on the whole sample
                # here (with this group's counts); this port selects on the group, as binsreg's.
                chosen = selectbins(g, gi:gi, pos, Ndist, Nclust, N)
                ismissing(chosen) || (nbins = chosen)
            end
        end
        (selection === :NA || knotlistON) && (nbins = nbins_full[1])
        if fullfewobs
            fewobs = true
            nbins = Int(eN)
        end

        # Lines 1103-1138: is the sample large enough for each object? (Each group judged on its
        # own, as in binsreg.)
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

        # Knots and bins (lines 1140-1194).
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
            kmat = [gxmin; uniqsorted(kmat[2:end])]
            if nbins != length(kmat) - 1
                warnif(quiet, "Repeated knots. Some bins dropped.")
                nbins = length(kmat) - 1
            end
            xcat = irecode_bins(g.x, kmat)
        end

        # Empty bins and bins with too few distinct values (lines 1197-1234). Without the
        # check (masspoints off or nolocalcheck) the fits would be undefined in an empty bin.
        !fewobs && !mp.localcheck && emptybins(xcat, nbins) && fail(EMPTYBINS)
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

        # Few observations: dots(0 0) and ci(0 0) at the mass points or bin midpoints, from a
        # quantile regression on bin dummies (lines 1318-1418).
        if dotsntot != 0 && fewobs
            warnif(quiet, "dots(0 0) is used.")
            deriv > 0 && warnif(quiet, "deriv(0 0) is used.")
            dx = masspointbins ? kmat[1:nbins] : (kmat[1:nbins] .+ kmat[2:nbins+1]) ./ 2
            b, V = bq_regress(g, LocalDesign(dummyspline(nbins), g.x, xcat, 0, g.W; constant = true), qopts, rng;
                              needV = cintot != 0, nbasis = nbins)
            lev = b[1:nbins] .+ ((nw > 0 ? dot(b[nbins+1:nbins+nw], wvec) : 0.0) + b[end])
            dotsT = (x = dx, isknot = fill(masspointbins, nbins), binid = collect(1:nbins), fit = lev)
            if cintot != 0
                warnif(quiet, "ci(0 0) is used.")
                Xm = hcat(Matrix{Float64}(I, nbins, nbins), repeat(wvec', nbins), ones(nbins))
                se = predse(Xm, V)
                z = norminvcdf(alpha)
                # Stata leaves CI_x empty here; the points are those of the dots.
                ciT = (x = dx, isknot = fill(masspointbins, nbins), binid = collect(1:nbins),
                       l = lev .- se .* z, r = lev .+ se .* z)
            end
        end

        dotsON = dotsntot != 0 && !fewobs && !dots_fewobs
        lineON = linengrid != 0 && !line_fewobs && !fewobs
        polyON = polyregngrid != 0 && !polyreg_fewobs
        ciON = cintot != 0 && !ci_fewobs && !fewobs
        cbON = cbngrid != 0 && !cb_fewobs && !fewobs
        same(p1, s1, p2, s2) = !ismissing(p1) && !ismissing(p2) && p1 == p2 && s1 == s2
        fitspline(p, s; ymean, dotsmean, needV) =
            qspline_fit(g, kmat, xcat, p, s, qopts, rng, collapse; ymean, dotsmean, needV)

        # Dots, line, CI and CB, each reusing an earlier fit of the same degree and smoothness.
        # A fit the CI or CB reuses carries its variance.
        dotsfit = linefit = cifit = cbfit = nothing
        if dotsON
            usereg = (same(dots_p, dots_s, ci_p, ci_s) && ciON) || (same(dots_p, dots_s, cb_p, cb_s) && cbON)
            dotsfit = fitspline(dots_p, dots_s; ymean = !usereg, dotsmean = dotsngrid_mean != 0, needV = usereg)
            dotsT = qplotmat(dotsfit, NaN, kmat, nbins, dots_p, dots_s, deriv, :dots, dotsngrid, wvec, asyvar,
                             dotsngrid_mean != 0)
        end
        if lineON
            if same(line_p, line_s, dots_p, dots_s) && dotsfit !== nothing
                linefit = dotsfit
            else
                usereg = (same(line_p, line_s, ci_p, ci_s) && ciON) || (same(line_p, line_s, cb_p, cb_s) && cbON)
                linefit = fitspline(line_p, line_s; ymean = !usereg, dotsmean = false, needV = usereg)
            end
            lineT = qplotmat(linefit, NaN, kmat, nbins, line_p, line_s, deriv, :line, linengrid, wvec, asyvar, false)
        end
        if polyON
            nw > 0 && warnif(quiet, "When additional covariates w are included, the polynomial fit may not always be close to the binscatter fit.")
            polyT, polyciT = qpolyfit(g, kmat, Int(polyreg), deriv, polyregngrid, polyregcingrid, wvec, qopts, rng, alpha)
        end
        if ciON
            if same(ci_p, ci_s, line_p, line_s) && linefit !== nothing
                cifit = linefit
            elseif same(ci_p, ci_s, dots_p, dots_s) && dotsfit !== nothing
                cifit = dotsfit
            end
            if cifit === nothing || (cingrid_mean != 0 && cifit.xmean === nothing && (dotsfit === nothing || dotsfit.xmean === nothing))
                cifit = fitspline(ci_p, ci_s; ymean = false, dotsmean = cingrid_mean != 0, needV = true)
            elseif cingrid_mean != 0 && cifit.xmean === nothing
                cifit = (b = cifit.b, V = cifit.V, xmean = dotsfit.xmean, ymean = cifit.ymean)
            end
            ciT = qplotmat(cifit, zci, kmat, nbins, ci_p, ci_s, deriv, :ci, cingrid, wvec, asyvar, cingrid_mean != 0)
        end
        if cbON
            if nsims < 2000 || simsgrid < 50
                warnif(quiet, "Setting at least nsims(2000) and simsgrid(50) is recommended to obtain the final results.")
            end
            cbfit = same(cb_p, cb_s, ci_p, ci_s) && cifit !== nothing ? cifit :
                    same(cb_p, cb_s, line_p, line_s) && linefit !== nothing ? linefit :
                    same(cb_p, cb_s, dots_p, dots_s) && dotsfit !== nothing ? dotsfit :
                    fitspline(cb_p, cb_s; ymean = false, dotsmean = false, needV = true)
            # The critical value from the basis and the constant. Stata keeps the constant in
            # the standard error of a derivative too, which does not involve it; the package
            # leaves it out unless STATA_HDFE_CONSTANT[] is set.
            ns = nseries(cb_p, cb_s, nbins)
            gx, _, gb = grids(kmat, simsgrid)
            basis = spdes(gx, kmat, gb, cb_p, deriv, cb_s)
            basis = hcat(basis, fill(deriv == 0 || STATA_HDFE_CONSTANT[] ? 1.0 : 0.0, size(basis, 1)))
            Vf = cbfit.V
            V = [Vf[1:ns, 1:ns] Vf[1:ns, end]; Vf[end:end, 1:ns] Vf[end, end]]
            cval = critical_value(rng, basis, predse(basis, V), V, nsims, macro_number(level / 100))
            cbT = qplotmat(cbfit, macro_number(cval), kmat, nbins, cb_p, cb_s, deriv, :cb, cbngrid, wvec, asyvar, false)
        end

        # Bins and their counts (lines 1897-1917).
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
    return Binsqreg(Ntotal, Float64(quantile), Float64(level), deriv, dots_p, dots_s, line_p, line_s,
        ci_p, ci_s, cb_p, cb_s,
        [g.cval for g in groups], [g.nbins for g in groups], Nclustlist, Ndistlist, [g.N for g in groups],
        imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, groups,
        stack(g -> g.dots), stack(g -> g.line), stack(g -> g.poly), stack(g -> g.polyci),
        stack(g -> g.ci), stack(g -> g.cb), stack(g -> g.bins),
        d.yname, d.xname, d.by === nothing ? nothing : d.byname, selectmethod, placement, selection,
        binsp, binss, vce)
end

# ----------------------------------------------------------------------------------------
# Display and plot

function Base.show(io::IO, ::MIME"text/plain", r::Binsqreg)
    println(io, "Binscatter plot, quantile")
    println(io, "Bin selection method: ", r.selectmethod)
    println(io, "Placement: ", r.placement)
    print(io, "Derivative: ", r.deriv)
    for g in r.groups
        println(io)
        r.byname === nothing || (println(io); print(io, "Group: ", r.byname, " = ", g.value))
        println(io)
        row(label, v; left = true) = println(io, left ? rpad(label, 29) : lpad(label, 29), " | ", v)
        println(io, hline(30), "+", hline(15))
        row("# of observations", f0(g.N))
        row("# of distinct values", f0(g.Ndist))
        row("# of clusters", f0(g.Nclust))
        println(io, hline(30), "+", hline(15))
        row("Bin/Degree selection:", "")
        p, s = r.selection === :P ? (r.binsp, r.binss) : (g.dots_p, g.dots_s)
        row("Degree of polynomial", f0(p); left = false)
        row("# of smoothness constraints", f0(s); left = false)
        row("# of bins", f0(g.nbins); left = false)
        if r.selectmethod != "User-specified"
            b, v = isnan(g.imse_bsq_dpi) ? (g.imse_bsq_rot, g.imse_var_rot) : (g.imse_bsq_dpi, g.imse_var_dpi)
            row("imse, bias^2", f3(b); left = false)
            row("imse, var.", f3(v); left = false)
        end
        println(io, hline(30), "+", hline(15))
        println(io)
        println(io, hline(9), "+", hline(30))
        println(io, " "^9, "|", " "^6, "p", " "^7, "s", " "^7, "df")
        println(io, hline(9), "+", hline(30))
        line(nm, p, s) = println(io, rpad(" " * nm, 9), "|", " "^6, rpad(string(p), 8), rpad(string(s), 8),
                                 (p - s + 1) * (g.nbins - 1) + p + 1)
        g.dots === nothing || line("dots", g.dots_p, g.dots_s)
        g.line === nothing || line("line", g.line_p, g.line_s)
        g.ci === nothing || line("CI", g.ci_p, g.ci_s)
        g.cb === nothing || line("CB", g.cb_p, g.cb_s)
        g.poly === nothing || println(io, rpad(" polyreg", 9), "|", " "^6, rpad(string(g.polyreg), 8), rpad("NA", 8), g.polyreg + 1)
        print(io, hline(9), "+", hline(30))
    end
end
Base.show(io::IO, r::Binsqreg) = show(io, MIME"text/plain"(), r)
StatsAPI.nobs(r::Binsqreg) = r.N

# The binscatter as binsreg's: a band, dots, a line and polynomial fit, and capped intervals for
# each group.
@recipe function f(r::Binsqreg)
    xguide --> r.xname
    yguide --> r.yname
    legend --> (r.byname !== nothing)
    for (gi, g) in enumerate(r.groups)
        col = BYCOLORS[mod1(gi, length(BYCOLORS))]
        label = r.byname === nothing ? "" : "$(r.byname)=$(g.value)"
        if g.cb !== nothing
            @series begin
                seriestype := :path
                fillrange := g.cb.l
                fillalpha --> 0.5
                linealpha := 0
                seriescolor := col
                primary := false
                g.cb.x, g.cb.r
            end
        end
        if g.dots !== nothing
            @series begin
                seriestype := :scatter
                seriescolor := col
                markerstrokewidth --> 0
                label := label
                g.dots.x, g.dots.fit
            end
        end
        for t in (g.line, g.poly)
            t === nothing && continue
            @series begin
                seriestype := :path
                seriescolor := col
                primary := false
                t.x, t.fit
            end
        end
        for t in (g.ci, g.polyci)
            t === nothing && continue
            @series begin
                seriestype := :path
                seriescolor := col
                primary := false
                capsegments(t.x, t.l, t.r)
            end
        end
    end
end
