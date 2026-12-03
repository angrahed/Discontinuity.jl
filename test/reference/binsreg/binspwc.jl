# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata file binspwc.ado and
# its Mata functions. GNU General Public License, version 3.
#
# binspwc: pairwise comparisons of the binscatter estimates of groups, over the support the
# groups share, with p-values from simulated suprema.

"""
    Binspwc

What [`binspwc`](@ref) returns, as Stata's e(): `N`, `p` and `s` of the bins, one row per pair of
groups in `stat` (statistic, first group, second group: group i against an earlier group j)
and `pval`, and by group `nbins_by`, `pwc_plist`, `pwc_slist`, `Nclust_by`, `Ndist_by`, `N_by`
and the IMSE terms. `byvalue` holds the groups' values, `grid` the evaluation points and
`tstat` the t-statistics of each pair's difference there (one column per row of `stat`).
p-values are simulated with Julia's random numbers.
"""
struct Binspwc
    N::Float64
    p::MaybeInt
    s::MaybeInt
    stat::Matrix{Float64}
    pval::Vector{Float64}
    nbins_by::Vector{Int}
    pwc_plist::Vector{Int}
    pwc_slist::Vector{Int}
    Nclust_by::Vector{MaybeInt}
    Ndist_by::Vector{MaybeInt}
    N_by::Vector{Float64}
    imse_var_rot::Vector{Float64}
    imse_bsq_rot::Vector{Float64}
    imse_var_dpi::Vector{Float64}
    imse_bsq_dpi::Vector{Float64}
    byvalue::Vector{Any}
    grid::Vector{Float64}
    tstat::Matrix{Float64}
    byname::String
    testtype::Symbol
    lp::Float64
    deriv::Int
    selectmethod::String
    placement::String
end

# strofreal() with its default format %9.0g: 7 significant digits and 7 decimals, or 3
# significant digits from 1e7 on.
function strofreal(x::Real)
    x = Float64(x)
    (x == 0 || !isfinite(x)) && return x
    a = abs(x)
    a >= 1e7 && return parse(Float64, @sprintf("%.2e", x))
    digits = max(1, min(7, 8 + floor(Int, log10(a))))
    return parse(Float64, @sprintf("%.*e", digits - 1, x))
end

# binspwc_locate: the bin of each point, bins closed on the left (and the last on both sides).
function locate(x::AbstractVector{Float64}, kmat::AbstractVector{Float64})
    nb = length(kmat) - 1
    bin = zeros(Int, length(x))
    for i in 1:nb, (r, v) in enumerate(x)
        (v >= kmat[i] && (i < nb ? v < kmat[i+1] : v <= kmat[i+1])) && (bin[r] = i)
    end
    any(==(0), bin) && fail("an evaluation point lies outside the bins of a group")
    return bin
end

# binspwc_pval: the share of simulated statistics of the difference of two groups' fits at
# least as extreme as `stat`, drawing the two groups' coefficients independently.
function pwc_pvalue(rng::AbstractRNG, numA, numB, seA, seB, stat::Float64, nsims::Int,
                    testtype::Symbol, lp::Float64)
    kA, kB = size(numA, 2), size(numB, 2)
    denom = sqrt.(seA .^ 2 .+ seB .^ 2)
    chunk = clamp(fld(5_000_000, max(1, size(numA, 1))), 1, max(nsims, 1))
    hits = 0
    i = 1
    while i <= nsims
        reps = min(chunk, nsims - i + 1)
        eps = randn(rng, kA + kB, reps)
        t = (numA * eps[1:kA, :] .- numB * eps[kA+1:end, :]) ./ denom
        hits += testtype === :l ? count(>=(stat), vec(maximum(t; dims = 1))) :
                testtype === :r ? count(<=(stat), vec(minimum(t; dims = 1))) :
                count(>=(stat), colnorm(t, lp))
        i += reps
    end
    return hits / nsims
end

"""
    binspwc(table, y, x; by, w = nothing, kw...)
    binspwc(y, x; by, w = nothing, kw...)

Pairwise comparisons of the binscatter estimates of the mean of `y` given `x` (or its
`deriv`-th derivative) across the groups of `by`, as Stata's `binspwc` (binsreg 2.2): for each
pair, a test that the two functions are equal (`testtype = :two`, the default), or that the
difference is at most (`:l`) or at least (`:r`) zero, over the grid of `simsgrid` points that
the groups' supports share.

Keywords are Stata's options: `pwc` (`(p, s)` of the spline used for testing, or `true`/
`false`), `bins`, `bynbins` (a number, or one per group), `binspos`, `pselect`, `sselect`,
`binsmethod`, `nbinsrot`, `samebinsby`, `randcut`, `lp`, `nsims`, `simsgrid`, `simsseed` (or
`rng`), `dfcheck`, `masspoints`, `vce` with `cluster`, `asyvar`, `at`, `weights` and
`weighttype`. Only least squares (`estmethod = :reg`) is ported.
"""
function binspwc(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                 by, w = nothing, weights = nothing, weighttype = :aweight, cluster = nothing, kw...)
    d = binsdata(table, y, x; w, weights, weighttype, cluster, by)
    return binspwc_data(d; kw...)
end

function binspwc(y::AbstractVector, x::AbstractVector; by, w = nothing, weights = nothing,
                 weighttype = :aweight, cluster = nothing, kw...)
    W = asmatrix(w, length(x))
    d = binsdata(y, x, W, weights, weighttype, cluster, by; wnames = ["w$j" for j in 1:size(W, 2)])
    return binspwc_data(d; kw...)
end

function binspwc_data(d::BinsData; deriv::Integer = 0, at = nothing, estmethod = :reg,
                      pwc = nothing, testtype = :two, lp = Inf, bins = nothing, bynbins = nothing,
                      binspos = :qs, pselect = nothing, sselect = nothing, binsmethod = :dpi,
                      nbinsrot = nothing, samebinsby::Bool = false, randcut = nothing,
                      nsims::Integer = 500, simsgrid::Integer = 20, simsseed = nothing,
                      rng::AbstractRNG = Random.default_rng(), dfcheck = (20, 30),
                      masspoints = :on, vce = :robust, asyvar::Bool = false,
                      numdist = nothing, numclust = nothing, quiet::Bool = false)
    Symbol(estmethod) === :reg || fail("estmethod = :$estmethod is not ported; only :reg is")
    d.by === nothing && fail("binspwc needs by")
    deriv = Int(deriv)
    deriv < 0 && fail("derivative incorrectly specified.")
    tt = Symbol(lowercase(String(testtype)))
    tt = tt in (:two, Symbol("2")) ? :two : tt
    tt in (:two, :l, :r) || fail("testtype = :$testtype is not one of :two, :l and :r")
    vce = vcename(vce)
    clusterON = vce === :cluster
    clusterON && d.cl === nothing && fail("vce = :cluster needs a cluster column")
    pos0 = binsposname(binspos)
    binsmethod = methodname(binsmethod)
    rng = simrng(simsseed, rng)
    lpv = lpnorm(lp)
    lpv < 1 && fail("lp has to be no less than 1.")
    !isinf(lpv) && tt !== :two && fail("Sup norm lp(inf) has to be used for one-sided tests.")

    # Lines 202-341: which of J or (p, s) to select, and the degree of the comparison.
    pwc = optspec(pwc)
    pwc === :F && (pwc = nothing)
    pwc === :T && pos0 === :user && (pwc = nothing)
    bynb = bynbins === nothing || bynbins === true ? Int[] : Int.(collect(bynbins))
    nbins_all = length(bynb) == 1 ? bynb[1] : missing
    plist, slist = intlist(pselect), intlist(sselect)
    any(<(deriv), plist) && fail("pselect() must be at least deriv")
    length(plist) == 1 && isempty(slist) && (slist = copy(plist))
    isempty(plist) && length(slist) == 1 && (plist = copy(slist))
    len_p, len_s = length(plist), length(slist)
    pos0 === :user && (bynbins !== nothing || pselect !== nothing || sselect !== nothing) &&
        fail("bynbins(), pselect() or sselect() incorrectly specified.")
    bv = bins === nothing ? nothing : optspec(bins)
    binsp, binss = bv === nothing ? (missing, missing) : (pfirst(bv), psecond(bv))
    bins !== nothing && !(bynbins === nothing || bynbins === true || bynb == [0]) &&
        fail("bynbins() or bins() is incorrectly specified.")
    selection = :none
    if (bins !== nothing || bynb == [0] || bynbins === true || bynbins === nothing) && pos0 !== :user
        selection = :J
        (len_p > 1 || len_s > 1) && fail("Only one p and one s are allowed to select # of bins.")
        isempty(plist) && (plist = [deriv])
        isempty(slist) && (slist = copy(plist))
        bins === nothing && ((binsp, binss) = (plist[1], slist[1]))
        len_p = len_s = 1
        isblankT(pwc) && (pwc = [binsp + 1, binss + 1])
    end
    pselectOK = selection !== :J && isblankT(pwc)
    pselectOK && !(bynbins === nothing || bynbins === true) && (len_p > 1 || len_s > 1) && (selection = :P)
    if len_p <= 1 && len_s <= 1 && selection !== :J
        selection = :NA
        if pwc === nothing
            pwc = bins !== nothing ? [binsp + 1, binss + 1] :
                  len_p == 1 && len_s == 1 ? [plist[1] + 1, slist[1] + 1] : [deriv + 1, deriv + 1]
        end
    end
    selection === :none && fail("Degree, smoothness, or # of bins are not correctly specified.")
    selectmethod = selection === :NA ? "User-specified" :
        (binsmethod === :dpi ? "IMSE-optimal plug-in choice" : "IMSE-optimal rule-of-thumb choice") *
        (selection === :J ? " (select # of bins)" : " (select degree and smoothness)")
    tsha_p, tsha_s = pfirst(pwc), psecond(pwc)
    if selection === :J && !ismissing(tsha_p) && tsha_p <= binsp
        tsha_p = tsha_s = binsp + 1
        warnif(quiet, "Degree for pwc() has been changed. It must be greater than the degree for bin selection.")
    end
    selection === :NA && warnif(quiet, "Testing procedures are valid when nbins() is much larger than the IMSE-optimal choice. Compare your choice with the IMSE-optimal one obtained by binsregselect.")
    mp = masspointflags(masspoints)
    mp.veryfew && fail("veryfew() not allowed for testing.")
    n1, n2 = dfchecks(dfcheck)
    lt(a, b) = !ismissing(a) && (ismissing(b) || a < b)
    (lt(tsha_p, tsha_s) || lt(binsp, binss)) && fail("p cannot be smaller than s.")
    (!ismissing(tsha_p) && !ismissing(binsp) && tsha_p <= binsp) && warnif(quiet, "p for testing <= p for bins() not suggested.")
    lt(tsha_p, deriv) && fail("p for test cannot be smaller than deriv.")
    (nsims < 2000 || simsgrid < 50) && warnif(quiet, "Setting at least nsims(2000) and simsgrid(50) is recommended to obtain the final results.")
    at === nothing && size(d.W, 2) > 0 && (at = :mean)

    # Groups, their ranges and the support they share (lines 494-538).
    bynum = length(d.bylevels)
    bynum == 1 && fail("More than one group is required.")
    groups = [subset(d, findall(==(k), d.by)) for k in 1:bynum]
    Nmat = [wsize(g.wt, nobs_(g)) for g in groups]
    Ntotal = sum(Nmat)          # binspwc.ado passes it through strofreal(), 3 digits from 1e7 on
    max_xmin = strofreal(maximum(g.x[1] for g in groups))
    min_xmax = strofreal(minimum(g.x[end] for g in groups))
    xmin = strofreal(minimum(g.x[1] for g in groups))
    xmax = strofreal(maximum(g.x[end] for g in groups))

    imse_var_rot, imse_bsq_rot = fill(NaN, bynum), fill(NaN, bynum)
    imse_var_dpi, imse_bsq_dpi = fill(NaN, bynum), fill(NaN, bynum)
    Ndistlist, Nclustlist = Vector{MaybeInt}(missing, bynum), Vector{MaybeInt}(missing, bynum)
    knotlistON = false
    fullkmat = Float64[]
    if pos0 === :user
        kn = Float64.(collect(binspos))
        (kn[1] <= max_xmin || kn[end] >= min_xmax) && fail("Inner knots specified out of allowed range.")
        knotlistON = true
        nbins_all = length(kn) + 1
        fullkmat = [xmin; kn; xmax]
    end
    selopts = (; deriv, binsmethod, nbinsrot, vce, masspoints, dfcheck = (n1, n2), rng, quiet = true)
    selectfullON = selection !== :NA && samebinsby
    if selectfullON
        eN = Float64(nobs_(d))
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
        binspcheck = ismissing(binsp) ? 6 : binsp
        nbinsrot === nothing && eN <= n1 + binspcheck + 1 + QROT && fail("Too few observations for bin selection.")
        randcut1k = randcut === nothing && Ntotal > 5000 ? macro_number(max(5000 / Ntotal, 0.01)) : randcut
        if selection === :J
            sel = select_bins(d; selopts..., bins = (binsp, binss), binspos = pos0, numdist = Ndist,
                              numclust = Nclust, randcut = randcut1k)
            nbins_all, rotfill = selected_nbins(sel, binsmethod, quiet)
        else
            sel = select_bins(d; selopts..., nbins = nbins_all, pselect = plist, sselect = slist,
                              binspos = pos0, numdist = Ndist, numclust = Nclust, randcut = randcut1k)
            (binsp, binss), rotfill = selected_ps(sel, binsmethod, quiet)
            tsha_p, tsha_s = binsp + 1, binss + 1
        end
        fill_imse!(imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, 1:bynum, sel, binsmethod, rotfill)
    end
    if (selectfullON || (selection === :NA && samebinsby)) && pos0 !== :user
        ismissing(nbins_all) && fail("samebinsby needs one number of bins for all groups")
        knotlistON = true
        fullkmat = pos0 === :es ? es_knots(xmin, xmax, nbins_all) :
                   nbins_all == 1 ? [xmin, xmax] : [xmin; binsreg_pctile(d.x, d.wt, nbins_all); xmax]
    end
    placement = pos0 === :user ? "User-specified" : pos0 === :es ? "Evenly-spaced" : "Quantile-spaced"
    pos0 === :user && (selectmethod = "User-specified")

    # The grid on the common support, and the controls.
    step = (min_xmax - max_xmin) / (simsgrid + 1)
    grid = [max_xmin + i * step for i in 1:simsgrid]
    wval = controlvalues(at, d)
    nw = length(wval)
    wvec = deriv == 0 && !asyvar ? wval : zeros(nw)

    # The loop over groups (lines 821-1178).
    nbinslist, plist_by, slist_by = Int[], Int[], Int[]
    num, denom, sesim, nummat = Vector{Float64}[], Vector{Float64}[], Vector{Float64}[], Matrix{Float64}[]
    stats = zeros(0, 3)
    pvals = Float64[]
    tcols = Vector{Float64}[]
    for (gi, g) in enumerate(groups)
        n = nobs_(g)
        gxmin = macro_number(g.x[1])
        N = Nmat[gi]
        eN = Float64(n)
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
        nbins = length(bynb) > 1 ? bynb[gi] : coalesce(nbins_all, 0)
        if selection !== :NA && !knotlistON
            binspcheck = ismissing(binsp) ? 6 : binsp
            nbinsrot === nothing && eN <= n1 + binspcheck + 1 + QROT && fail("Too few observations for bin selection.")
            randcut1k = randcut === nothing && N > 5000 ? macro_number(max(5000 / N, 0.01)) : randcut
            if selection === :J
                sel = select_bins(g; selopts..., bins = (binsp, binss), binspos = pos0, numdist = Ndist,
                                  numclust = Nclust, randcut = randcut1k)
                nbins, rotfill = selected_nbins(sel, binsmethod, quiet)
            else
                # binspwc.ado selects the degree on the whole sample here (with this group's
                # counts); this port, as the R package, selects it on the group.
                sel = select_bins(g; selopts..., nbins, pselect = plist, sselect = slist,
                                  binspos = pos0, numdist = Ndist, numclust = Nclust, randcut = randcut1k)
                (binsp, binss), rotfill = selected_ps(sel, binsmethod, quiet)
                tsha_p, tsha_s = binsp + 1, binss + 1
            end
            fill_imse!(imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, gi:gi, sel, binsmethod, rotfill)
        end
        (nbins - 1) * (tsha_p - tsha_s + 1) + tsha_p + 1 + n2 >= eN &&
            warnif(quiet, "Too small effective sample size for testing shape.")
        kmat = knotlistON ? fullkmat :
               pos0 === :es ? es_knots(gxmin, macro_number(g.x[end]), nbins) :
               nbins == 1 ? [gxmin, macro_number(g.x[end])] :
               [gxmin; binsreg_pctile(g.x, g.wt, nbins); macro_number(g.x[end])]
        kmat = [gxmin; uniqsorted(kmat[2:end])]        # the group's smallest x first
        if nbins != length(kmat) - 1
            warnif(quiet, "Repeated knots. Some bins dropped.")
            nbins = length(kmat) - 1
        end
        xcat = irecode_bins(g.x, kmat)
        push!(nbinslist, nbins); push!(plist_by, tsha_p); push!(slist_by, tsha_s)
        if mp.localcheck
            uniqmin = nbins == length(unique(xcat)) ? binsreg_uniq(g.x, xcat, nbins)[1] : 0
            uniqmin == 0 && warnif(quiet, "There are empty bins. Specify a smaller number in nbins().")
            uniqmin < tsha_p + 1 && warnif(quiet, "Some bins have too few distinct x-values for testing.")
        end

        fit = stata_regress(g.y, hcat(spdes(g.x, kmat, xcat, tsha_p, 0, tsha_s), g.W), g.wt; vce, cluster = g.cl)
        basis = spdes(grid, kmat, locate(grid, kmat), tsha_p, deriv, tsha_s)
        Xm = hcat(basis, repeat(wvec', length(grid)))
        ns = size(basis, 2)
        push!(num, Xm * fit.b); push!(denom, predse(Xm, fit.V))
        push!(sesim, predse(basis, fit.V[1:ns, 1:ns]))
        push!(nummat, basis * sqrtcov(fit.V[1:ns, 1:ns]))

        # Pairwise comparisons with the earlier groups.
        for gr in 1:gi-1
            t = (num[gi] .- num[gr]) ./ sqrt.(denom[gi] .^ 2 .+ denom[gr] .^ 2)
            # binspwc.ado leaves out the absolute value in the two-sided Lp statistic (the
            # simulated statistics have it); this port takes it.
            st = tt === :l ? maximum(t) : tt === :r ? minimum(t) : shapestat(t, 3, lpv)
            stats = vcat(stats, [st gi gr])
            push!(tcols, t)
            push!(pvals, pwc_pvalue(rng, nummat[gi], nummat[gr], sesim[gi], sesim[gr], st, nsims, tt, lpv))
        end
    end

    return Binspwc(Ntotal, binsp, binss, stats, pvals, nbinslist, plist_by, slist_by, Nclustlist,
        Ndistlist, Nmat, imse_var_rot, imse_bsq_rot, imse_var_dpi, imse_bsq_dpi, d.bylevels, grid,
        reduce(hcat, tcols; init = zeros(length(grid), 0)), d.byname,
        tt, lpv, deriv, selectmethod, placement)
end
