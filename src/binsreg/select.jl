# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata file binsregselect.ado
# and its Mata functions. GNU General Public License, version 3.
#
# binsregselect: the IMSE-optimal number of bins, by a rule of thumb (ROT) and by direct
# plug-in (DPI), or the IMSE-optimal degree and smoothness for a given number of bins.

"""
    BinsregSelect

What [`binsregselect`](@ref) returns: the numbers of bins chosen by each method (`nbinsrot_poly`,
`nbinsrot_regul`, `nbinsrot_uknot`, `nbinsdpi`, `nbinsdpi_uknot`), the degrees and smoothness
that go with them (`prot_poly`, `srot_poly`, ...), the IMSE terms (`imse_bsq_rot`,
`imse_var_rot`, `imse_bsq_dpi`, `imse_var_dpi`), the knots of the selected bins (`knot`) and, for
each (p, s) pair tried, the same by pair (`m_p`, `m_s`, `m_nbinsdpi`, ...): what Stata's
binsregselect leaves in e(). A missing number of bins or degree is `missing`, a missing IMSE
term `NaN`. With `savegrid = true`, `grid` holds the evaluation grid Stata's savegrid() writes.
"""
struct BinsregSelect
    N::Float64
    Ndist::MaybeInt
    Nclust::MaybeInt
    eN::Float64
    deriv::Int
    imse_bsq_rot::Float64
    imse_var_rot::Float64
    imse_bsq_dpi::Float64
    imse_var_dpi::Float64
    nbinsrot_poly::MaybeInt
    nbinsrot_regul::MaybeInt
    nbinsrot_uknot::MaybeInt
    nbinsdpi::MaybeInt
    nbinsdpi_uknot::MaybeInt
    prot_poly::MaybeInt
    prot_regul::MaybeInt
    prot_uknot::MaybeInt
    pdpi::MaybeInt
    pdpi_uknot::MaybeInt
    srot_poly::MaybeInt
    srot_regul::MaybeInt
    srot_uknot::MaybeInt
    sdpi::MaybeInt
    sdpi_uknot::MaybeInt
    knot::Vector{Float64}
    m_p::Vector{Int}
    m_s::Vector{Int}
    m_nbinsrot_poly::Vector{MaybeInt}
    m_nbinsrot_regul::Vector{MaybeInt}
    m_nbinsrot_uknot::Vector{MaybeInt}
    m_nbinsdpi::Vector{MaybeInt}
    m_nbinsdpi_uknot::Vector{MaybeInt}
    m_imse_bsq_rot::Vector{Float64}
    m_imse_var_rot::Vector{Float64}
    m_imse_bsq_dpi::Vector{Float64}
    m_imse_var_dpi::Vector{Float64}
    selectJ::Bool
    nbins::MaybeInt                 # the given number of bins when degree and smoothness are selected
    method::String
    placement::String
    useeffn::Union{Nothing,Float64}
    grid::Union{Nothing,NamedTuple}
end

# Regularisation constants of binsregselect.ado.
const QROT = 2
const ROT_LB = 1
const DEN_ALP = 0.975

# imse_v_cons: the constant of the variance term.
function imse_v_cons(p::Int, deriv::Int)
    m = p + 1
    deriv == 0 && return Float64(m)
    V = [1 / (i + j - 1) for i in 1:m, j in 1:m]
    Vd = [i > deriv && j > deriv ?
          1 / (i + j - 1 - 2deriv) * derivfactor(i - 1, deriv) * derivfactor(j - 1, deriv) : 0.0
          for i in 1:m, j in 1:m]
    return tr(invsym(V)[1] * Vd)
end

# imse_b_cons: the constant of the bias term (of a polynomial of degree p), in doubles as Mata
# computes it: the squares overflow whole numbers from m = 13 on.
function imse_b_cons(p::Int, deriv::Int)
    m = p + 1 - deriv
    return 1 / (2m + 1) / derivfactor(m, m)^2 / (derivfactor(2m, m) / derivfactor(m, m))^2
end

# The knots on the normalised scale z in [0, 1]: evenly spaced (the step and the knots pass
# through macros) or at the quantiles of z.
function zknots(z::Vector{Float64}, wt::Weights, J::Int, binspos::Symbol)
    if binspos === :es
        step = macro_number(1 / J)
        return [macro_number(0 + step * (i - 1)) for i in 1:J+1]
    end
    J == 1 && return [0.0, 1.0]
    return [0.0; binsreg_pctile(z, wt, J); 1.0]
end

# The first knot and the distinct inner and outer knots after it (uniqrows()).
uniqknots(k::Vector{Float64}) = [k[1]; uniqsorted(k[2:end])]

# The ROT IMSE terms (binsregselect_rot_fast, or the regressions of the ado-file with weights
# or a derivative): a global polynomial of degree p + 2 in z for the mean and the second
# moment, and the normal density for the design.
function rot_imse(y, z, W, wt::Weights, p::Int, deriv::Int, binspos::Symbol, rotnorm::Bool, ab = nothing)
    n = length(z)
    k = p + QROT
    P = Matrix{Float64}(undef, n, k)
    for j in 1:k
        P[:, j] = z .^ j
    end
    if ab === nothing
        L = LocalDesign(nothing, z, Int[], 0, hcat(P, W); constant = true)
        fit1 = regress(y, L, wt)
        fit2 = regress(y .^ 2, L, wt)
        s2 = predict(L, fit2.b) .- predict(L, fit1.b) .^ 2
    else
        # reghdfe, and its fitted values with the effects (`predict, xbd`), which are missing
        # outside its sample.
        L = LocalDesign(nothing, z, Int[], 0, hcat(P, W))
        h1 = hdfe_regress(y, L, wt, ab)
        h2 = hdfe_regress(y .^ 2, L, wt, ab)
        xbd(h, v) = (out = fill(NaN, n); out[h.rows] = v[h.rows] .- h.resid; out)
        s2 = xbd(h2, y .^ 2) .- xbd(h1, y) .^ 2
        fit1 = h1.fit
    end
    fz = nothing
    if rotnorm
        zbar, zsd = wmeansd(z, wt)
        cutval = normpdf(norminvcdf(DEN_ALP)) / zsd
        fz = max.(normpdf.((z .- zbar) ./ zsd) ./ zsd, cutval)
        s2 = binspos === :es ? s2 ./ fz : s2 .* fz .^ (2deriv)
    end
    present_ = findall(!isnan, s2)
    imse_v = macro_number(macro_number(wmean(s2[present_], wt[present_])) * imse_v_cons(p, deriv))
    mu = zeros(n)
    for (c, i) in enumerate(p+1:p+QROT)
        mu .+= z .^ (i - p - 1) .* derivfactor(i, p + 1) .* fit1.b[p+c]
    end
    mu = mu .^ 2
    rotnorm && binspos === :qs && (mu = mu ./ fz .^ (2p + 2 - 2deriv))
    imse_b = macro_number(macro_number(wmean(mu, wt)) * imse_b_cons(p, deriv))
    return imse_b, imse_v
end

# The DPI IMSE terms for given knots (the "Start computation" block of the ado-file and its
# helper bins_imse): the leading bias of the degree-p spline, from a spline of degree p + 1,
# and the average variance of the degree-p fit.
function dpi_imse(y, z, W, wt::Weights, kmat, zcat, p::Int, s::Int, deriv::Int, J::Int,
                  vce::Symbol, cl, ab = nothing)
    S1 = Spline(kmat, p + 1, s + 1)
    L1 = LocalDesign(S1, z, zcat, 0, W)
    b1 = ab === nothing ? regress(y, L1, wt).b : hdfe_regress(y, L1, wt, ab).fit.b
    derivfit = predict(LocalDesign(S1, z, zcat, p + 1), b1[1:ncols(S1)])
    biasterm = derivfit .* bias_vec(z, zcat, kmat, p, 0)
    biasterm_v = deriv > 0 ? derivfit .* bias_vec(z, zcat, kmat, p, deriv) : biasterm
    S = Spline(kmat, p, s)
    LB = LocalDesign(S, z, zcat, 0, W)
    B = splinepart(LB)
    Xm = deriv == 0 ? B : LocalDesign(S, z, zcat, deriv)
    if p == 0 && s == 0 && deriv == 0 && !hasweights(wt)
        projbias = binmean(biasterm, zcat, J)
    else
        projbias = predict(Xm, regress(biasterm, B, wt).b)
    end
    imse_b = macro_number(macro_number(wmean((biasterm_v .- projbias) .^ 2, wt)) * Float64(J)^(2(p + 1 - deriv)))
    ns = ncols(S)
    if ab === nothing
        V = regress(y, LB, wt; vce, cluster = cl).V
        se2 = predse(Xm, V[1:ns, 1:ns]) .^ 2
    else
        # With the constant reghdfe adds, which a derivative does not involve (Stata adds it
        # to every derivative's variance).
        Vf = hdfe_regress(y, LB, wt, ab; vce, cluster = cl).fit.V
        if deriv == 0 || STATA_HDFE_CONSTANT[]
            V = [Vf[1:ns, 1:ns] Vf[1:ns, end]; Vf[end:end, 1:ns] Vf[end, end]]
            se2 = predse(LocalDesign(S, z, zcat, deriv; constant = true), V) .^ 2
        else
            se2 = predse(Xm, Vf[1:ns, 1:ns]) .^ 2
        end
    end
    imse_v = macro_number(macro_number(wmean(se2, wt)) / Float64(J)^(1 + 2deriv))
    return imse_b, imse_v
end

# J from the IMSE terms: ceil((2 (p + 1 - deriv) B / ((1 + 2 deriv) V))^(1 / (2p + 3)) n^(...)).
optimalJ(imse_b, imse_v, p, deriv, n = 1.0) =
    stata_ceil(stata_pow(imse_b * 2 * (p + 1 - deriv) / (imse_v * (1 + 2deriv)), 1 / (2p + 3)) * n^(1 / (2p + 3)))

# findmindex: the position of the value closest to J (the first of ties; missing values last).
function findmindex(v::AbstractVector, J)
    d = [ismissing(a) || ismissing(J) ? Inf : abs(a - J) for a in v]
    return argmin(d)
end

"""
    binsregselect(table, y, x; w = nothing, kw...)
    binsregselect(y, x; w = nothing, kw...)

The number of bins for binscatter estimation that minimises the integrated mean squared error
(IMSE), by a rule of thumb and by direct plug-in, as Stata's `binsregselect` (binsreg 2.2,
Cattaneo, Crump, Farrell and Feng); or, with `nbins` given and several degrees in `pselect` or
`sselect`, the IMSE-optimal degree and smoothness.

Keywords are Stata's options: `deriv`, `bins = (p, s)`, `pselect`, `sselect`, `nbins` (a number,
a vector to choose from, or `nothing` to select), `binspos` (`:qs` quantile-spaced, `:es` evenly
spaced), `binsmethod` (`:dpi` or `:rot`), `nbinsrot`, `simsgrid`, `savegrid` (a Bool),
`dfcheck = (n1, n2)`, `masspoints` (`:on`, `:off`, `:noadjust`, `:nolocalcheck`, `:veryfew`),
`vce` (`:robust`, `:ols`, `:hc2`, `:hc3`, `:cluster`), `weights` and `weighttype`
(`:fweight`, `:aweight`, `:pweight`), `absorb`, `useeffn`, `randcut` (a share between 0 and 1,
drawn with `rng`, so not Stata's draw), `norotnorm`. A `cluster` column asks for cluster-robust
inference: `vce` is then `:cluster` unless given, and another `vce` is replaced by it with a
warning. Controls `w` are column names; with vectors, a vector, a matrix or a vector of
vectors, named `w1`, `w2`, ... Rows with a missing, NaN or infinite value are dropped as Stata
drops missing values.
"""
function binsregselect(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                       w = nothing, weights = nothing, weighttype = :aweight, cluster = nothing, absorb = nothing,
                       vce = nothing, quiet::Bool = false, kw...)
    @nospecialize
    d = binsdata(table, y, x; w, weights, weighttype, cluster, absorb)
    return select_bins(d; vce = clustervce(vce === nothing ? nothing : vcename(vce), d.cl !== nothing, :robust; quiet), quiet, kw...)
end

function binsregselect(y::AbstractVector, x::AbstractVector; w = nothing, weights = nothing,
                       weighttype = :aweight, cluster = nothing, absorb = nothing,
                       vce = nothing, quiet::Bool = false, kw...)
    @nospecialize
    d = vectordata(y, x, w, weights, weighttype, cluster, nothing; absorb)
    return select_bins(d; vce = clustervce(vce === nothing ? nothing : vcename(vce), d.cl !== nothing, :robust; quiet), quiet, kw...)
end

# binsregselect's options, each in one concrete form, so that the selection itself is compiled
# once whatever the types the keywords were given in. binsreg, binstest, binspwc and binsqreg
# call `select_bins(d; kw...)` too, with the variance already settled: the cluster rule
# (`clustervce`) belongs to the commands, and here a variance is taken as given.
struct SelectOptions
    deriv::Int
    bins::Union{Nothing,Vector{Int}}        # bins(): nothing, or what was given of p and s
    pselect::Union{Nothing,Vector{Int}}
    sselect::Union{Nothing,Vector{Int}}
    binspos::Symbol                         # :qs or :es
    nbins::Vector{Int}                      # [0]: select the number of bins
    binsmethod::Symbol
    nbinsrot::Union{Nothing,Int}
    simsgrid::Int
    savegrid::Bool
    dfcheck::Tuple{Int,Int}
    masspoints::Symbol
    vce::Symbol
    useeffn::Union{Nothing,Float64}
    randcut::Union{Nothing,Float64}
    norotnorm::Bool
    numdist::Union{Nothing,Int}
    numclust::Union{Nothing,Int}
    rng::AbstractRNG
    quiet::Bool
end

const SELECT_KEYWORDS = (deriv = 0, bins = nothing, pselect = nothing, sselect = nothing, binspos = :qs,
                         nbins = nothing, binsmethod = :dpi, nbinsrot = nothing, simsgrid = 20, savegrid = false,
                         dfcheck = (20, 30), masspoints = :on, vce = :robust, useeffn = nothing, randcut = nothing,
                         norotnorm = false, numdist = nothing, numclust = nothing, rng = nothing, quiet = false)

# A count a command passes on (numdist, numclust): nothing or missing when it has none.
countoption(v, what::String) = v === nothing || ismissing(v) ? nothing : intornothing(v, what)

SelectOptions(; kw...) = SelectOptions(values(kw))
function SelectOptions(@nospecialize(kw::NamedTuple))
    k = keywords(SelectOptions, kw, SELECT_KEYWORDS)
    deriv, simsgrid = wholekeyword(k, :deriv), wholekeyword(k, :simsgrid)
    deriv < 0 && fail("deriv() incorrectly specified.")
    simsgrid < 0 && fail("simsgrid() incorrectly specified.")
    pos = binsposname(k[:binspos])
    pos === :user && fail("binsregselect takes binspos = :qs or :es")
    bins, nbins, useeffn = k[:bins], k[:nbins], k[:useeffn]
    if useeffn !== nothing
        (useeffn isa Real && useeffn > 0) || fail("useeffn() takes a positive number")
    end
    return SelectOptions(deriv, bins === nothing ? nothing : psvalues(bins, "bins()"),
                         intoption(k[:pselect], "pselect()"), intoption(k[:sselect], "sselect()"), pos,
                         nbins === nothing || nbins === true ? [0] : intoption(nbins, "nbins()"),
                         methodname(k[:binsmethod]), intornothing(k[:nbinsrot], "nbinsrot()"), simsgrid,
                         flagkeyword(k, :savegrid), dfchecks(k[:dfcheck]), masspointname(k[:masspoints]),
                         vcename(k[:vce]), useeffn === nothing ? nothing : Float64(useeffn),
                         randcutoption(k[:randcut]), flagkeyword(k, :norotnorm), countoption(k[:numdist], "numdist()"),
                         countoption(k[:numclust], "numclust()"), rngkeyword(k), flagkeyword(k, :quiet))
end

select_bins(d::BinsData; kw...) = select_bins(d, SelectOptions(values(kw)))

function select_bins(d::BinsData, o::SelectOptions)
    (; deriv, binspos, binsmethod, nbinsrot, simsgrid, savegrid, vce, useeffn, randcut, norotnorm, numdist,
     numclust, rng, quiet) = o
    mp = masspointflags(o.masspoints)
    n1, n2 = o.dfcheck

    # Lines 50-172: which of J, or p and s, to select, and the (p, s) pairs to try.
    nbinslist = o.nbins
    selectJ = nbinslist == [0] || length(nbinslist) > 1 || o.bins !== nothing ? :J : :none
    plist = o.pselect === nothing ? Int[] : o.pselect
    any(<(deriv), plist) && fail("pselect() must be at least deriv")
    slist = o.sselect === nothing ? Int[] : o.sselect
    if o.bins !== nothing
        b = o.bins
        plist = isempty(b) ? [deriv] : [b[1]]
        slist = length(b) < 2 ? plist : [b[2]]
    end
    lp, ls = length(plist), length(slist)
    (lp, ls) in ((1, 0), (0, 1), (1, 1)) && (selectJ = :J)
    if selectJ === :J
        (lp > 1 || ls > 1) && fail("Only one p and one s are allowed.")
        isempty(plist) && (plist = [deriv])
        isempty(slist) && (slist = plist)
    end
    (length(plist) > 1 || length(slist) > 1) && selectJ !== :J && (selectJ = :ps)
    selectJ === :none && fail("Degree, smoothness, or # of bins are not correctly specified.")
    pairs = if selectJ === :ps
        if isempty(slist)
            [(p, p) for p in plist]
        elseif isempty(plist)
            [(s, s) for s in slist]
        else
            c = [(p, s) for p in plist for s in slist if p >= s]
            isempty(c) && fail("degree and smoothness incompatible")
            c
        end
    else
        [(plist[1], slist[1])]
    end
    any(ps -> ps[1] < ps[2], pairs) && fail("p cannot be smaller than s.")
    pairs = [ps for ps in pairs if ps[1] >= deriv]
    isempty(pairs) && fail("Degree and smoothness incorrectly specified.")
    ncom = length(pairs)

    clusterON = vce === :cluster
    clusterON && d.cl === nothing && fail("vce = :cluster needs a cluster column")
    rot_fewobs = mp.veryfew
    dpi_fewobs = mp.veryfew
    mp.veryfew && warnif(quiet, "masspoints(veryfew) not allowed for bin selection.")
    localcheck = mp.localcheck

    # The sample, its effective size and the subsample for selection.
    n = nobs_(d)
    N = wsize(d.wt, n)
    xmin, xmax = macro_number(d.x[1]), macro_number(d.x[end])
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
    s_ = d
    eN_sub, Ndist_sub, Nclust_sub = eN, Ndist, Nclust
    if randcut !== nothing
        s_ = subset(d, findall(rand(rng, n) .<= randcut))
        nobs_(s_) == 0 && fail("randcut($randcut) leaves no observations for bin selection.")
        eN_sub = Float64(nobs_(s_))
        if mp.massadj
            Ndist_sub = ndistinct(s_.x)
            eN_sub = min(eN_sub, Ndist_sub)
        end
        if clusterON
            Nclust_sub = nclusters(s_.cl)
            eN_sub = min(eN_sub, Nclust_sub)
        end
    end
    zmin, zmax = macro_number(s_.x[1]), macro_number(s_.x[end])
    z = (s_.x .- zmin) ./ (zmax - zmin)
    y, W, wt = s_.y, s_.W, s_.wt

    m_imse_bsq_rot = fill(NaN, ncom); m_imse_var_rot = fill(NaN, ncom)
    m_imse_bsq_dpi = fill(NaN, ncom); m_imse_var_dpi = fill(NaN, ncom)
    m_J_rot_unreg = Vector{MaybeInt}(missing, ncom); m_J_rot_reg = Vector{MaybeInt}(missing, ncom)
    m_J_rot_uniq = Vector{MaybeInt}(missing, ncom); m_J_dpi = Vector{MaybeInt}(missing, ncom)
    m_J_dpi_uniq = Vector{MaybeInt}(missing, ncom)
    dpivce, dpicl = vce, s_.cl
    zcat = Int[]
    kmat = Float64[]

    for (num, (p, s)) in enumerate(pairs)
        # Rule of thumb (lines 406-548).
        J_rot_reg::MaybeInt = nbinsrot === nothing ? missing : nbinsrot
        J_rot_unreg::MaybeInt = missing
        if ismissing(J_rot_reg) && !rot_fewobs && eN_sub <= n1 + p + 1 + QROT
            rot_fewobs = true
            warnif(quiet, "Too small effective sample size for bin selection.")
        end
        if !rot_fewobs && ismissing(J_rot_reg)
            imse_b, imse_v = rot_imse(y, z, W, wt, p, deriv, binspos, !norotnorm, s_.absorb)
            J_rot_unreg = optimalJ(imse_b, imse_v, p, deriv, eN_sub)
            reg = stata_ceil((2 * (p + 1 - deriv) / (1 + 2deriv) * ROT_LB * eN_sub)^(1 / (2p + 3)))
            J_rot_reg = ismissing(J_rot_unreg) ? reg : max(J_rot_unreg, reg)
            m_imse_bsq_rot[num] = imse_b
            m_imse_var_rot[num] = imse_v
        end

        # Repeated knots (lines 550-583).
        J_rot_uniq = J_rot_reg
        if (binsmethod === :dpi || localcheck) && !mp.veryfew
            ismissing(J_rot_reg) && fail("Too small effective sample size for bin selection.")
            kmat = uniqknots(zknots(z, wt, J_rot_reg, binspos))
            J_rot_uniq = length(kmat) - 1
            binsmethod === :dpi && !dpi_fewobs && (zcat = irecode_bins(z, kmat))
        end

        # Direct plug-in (lines 585-801).
        J_dpi::MaybeInt = missing
        if !ismissing(J_rot_uniq) && binsmethod === :dpi && !mp.veryfew
            if (p - s + 1) * (J_rot_uniq - 1) + p + 2 + n2 >= eN_sub
                warnif(quiet, "Too small effective sample size for DPI selection.")
                dpi_fewobs = true
            end
            if localcheck && !dpi_fewobs
                uniqmin = 0
                if J_rot_uniq == length(unique(zcat))
                    uniqmin = binsreg_uniq(z, zcat, J_rot_uniq)[1]
                else
                    warnif(quiet, "There are empty bins.")
                end
                if uniqmin < p + 1
                    dpi_fewobs = true
                    warnif(quiet, "Some bins have too few distinct x-values for DPI selection.")
                end
            end
        else
            dpi_fewobs = true
        end
        if binsmethod === :dpi && !dpi_fewobs
            # Mass points: cluster by distinct values of x, unless clusters are fewer.
            if mp.massadj
                if !clusterON
                    dpivce, dpicl = :cluster, clustercodes(z)
                elseif s_.absorb === nothing && Nclust_sub > Ndist_sub
                    dpivce, dpicl = :cluster, clustercodes(z)
                    warnif(quiet, "# of mass points < # of clusters. vce option overridden.")
                end
            end
            imse_b, imse_v = dpi_imse(y, z, W, wt, kmat, zcat, p, s, deriv, J_rot_uniq, dpivce, dpicl, s_.absorb)
            J_dpi = optimalJ(imse_b, imse_v, p, deriv)
            m_imse_bsq_dpi[num] = imse_b
            m_imse_var_dpi[num] = macro_number(imse_v * eN_sub)
        end
        J_dpi_uniq = J_dpi

        # useeffn() or a subsample rescale every J (lines 806-817).
        if useeffn !== nothing || randcut !== nothing
            scaling = macro_number(useeffn !== nothing ? (useeffn / eN)^(1 / (2p + 3)) : (eN / eN_sub)^(1 / (2p + 3)))
            sc(J) = ismissing(J) ? missing : stata_ceil(J * scaling)
            J_rot_unreg, J_rot_reg, J_rot_uniq = sc(J_rot_unreg), sc(J_rot_reg), sc(J_rot_uniq)
            J_dpi, J_dpi_uniq = sc(J_dpi), sc(J_dpi_uniq)
        end
        m_J_rot_unreg[num] = J_rot_unreg; m_J_rot_reg[num] = J_rot_reg
        m_J_rot_uniq[num] = J_rot_uniq; m_J_dpi[num] = J_dpi; m_J_dpi_uniq[num] = J_dpi_uniq
    end

    # Lines 828-864: the choice among pairs, or among the given numbers of bins.
    names_ = (:rot_unreg, :rot_reg, :rot_uniq, :dpi, :dpi_uniq)
    mats = (m_J_rot_unreg, m_J_rot_reg, m_J_rot_uniq, m_J_dpi, m_J_dpi_uniq)
    Jsel = Dict{Symbol,MaybeInt}()
    ord = Dict{Symbol,Tuple{Int,Int}}()
    ind = Dict{Symbol,Int}()
    imse_dpi_upd = nothing
    if selectJ === :ps
        target = nbinslist[1]
        for (nm, m) in zip(names_, mats)
            ind[nm] = findmindex(m, target)
            ord[nm] = pairs[ind[nm]]
            Jsel[nm] = target
        end
        if target != coalesce(m_J_dpi[ind[:dpi]], -1)
            # bins_imse: the DPI terms at the given number of bins.
            p, s = ord[:dpi]
            kz = zknots(z, wt, target, binspos)
            imse_b, imse_v = dpi_imse(y, z, W, wt, kz, irecode_bins(z, kz), p, s, deriv, target, dpivce, dpicl, s_.absorb)
            imse_dpi_upd = (imse_b, macro_number(imse_v * eN_sub))
        end
    else
        for (nm, m) in zip(names_, mats)
            Jsel[nm] = length(nbinslist) > 1 ? nbinslist[findmindex(nbinslist, m[1])] : m[1]
            ord[nm] = pairs[1]
            ind[nm] = 1
        end
    end

    # The knots of the selected bins on the scale of x (lines 867-913).
    Jselected::MaybeInt = missing
    psel = (0, 0)
    if binsmethod === :rot && !rot_fewobs
        Jselected, psel = Jsel[:rot_uniq], ord[:rot_uniq]
    elseif binsmethod === :dpi && !dpi_fewobs
        Jselected, psel = Jsel[:dpi], ord[:dpi]
    end
    knot = Float64[]
    if !ismissing(Jselected) && useeffn === nothing
        knot = if binspos === :es
            # binsregselect.ado steps by 1 / J from xmin, so its knots end at xmin + 1 rather
            # than at xmax. These knots span [xmin, xmax].
            es_knots(xmin, xmax, Jselected)
        elseif Jselected > 1
            [xmin; binsreg_pctile(d.x, d.wt, Jselected); xmax]
        else
            [xmin, xmax]
        end
        knot = uniqknots(knot)
        Jselected = length(knot) - 1
        binsmethod === :dpi && (Jsel[:dpi_uniq] = Jselected)
    end

    if selectJ === :ps
        imse_bsq_rot = m_imse_bsq_rot[ind[:rot_unreg]]
        imse_var_rot = m_imse_var_rot[ind[:rot_unreg]]
        imse_bsq_dpi, imse_var_dpi = imse_dpi_upd !== nothing ? imse_dpi_upd :
            (m_imse_bsq_dpi[ind[:dpi]], m_imse_var_dpi[ind[:dpi]])
    else
        imse_bsq_rot, imse_var_rot = m_imse_bsq_rot[1], m_imse_var_rot[1]
        imse_bsq_dpi, imse_var_dpi = m_imse_bsq_dpi[1], m_imse_var_dpi[1]
    end

    grid = nothing
    if savegrid
        if !isempty(knot)
            g, isk, bin = grids(knot, simsgrid)
            grid = merge((; Symbol(d.xname) => g, binsreg_isknot = isk, binsreg_bin = bin),
                         NamedTuple(Symbol(nm) => zeros(length(g)) for nm in d.wnames))
        else
            warnif(quiet, "Grid not saved. Selection fails or useeffn() is specified.")
        end
    end

    method = (binsmethod === :dpi ? "IMSE-optimal plug-in choice" : "IMSE-optimal rule-of-thumb choice") *
             (selectJ === :J ? " (select # of bins)" : " (select degree and smoothness)")
    placement = binspos === :es ? "Evenly-spaced" : "Quantile-spaced"
    pm(nm) = ord[nm][1]
    sm(nm) = ord[nm][2]
    return BinsregSelect(N, Ndist, Nclust, eN, deriv, imse_bsq_rot, imse_var_rot, imse_bsq_dpi, imse_var_dpi,
        Jsel[:rot_unreg], Jsel[:rot_reg], Jsel[:rot_uniq], Jsel[:dpi], Jsel[:dpi_uniq],
        pm(:rot_unreg), pm(:rot_reg), pm(:rot_uniq), pm(:dpi), pm(:dpi_uniq),
        sm(:rot_unreg), sm(:rot_reg), sm(:rot_uniq), sm(:dpi), sm(:dpi_uniq),
        knot, first.(pairs), last.(pairs), m_J_rot_unreg, m_J_rot_reg, m_J_rot_uniq, m_J_dpi, m_J_dpi_uniq,
        m_imse_bsq_rot, m_imse_var_rot, m_imse_bsq_dpi, m_imse_var_dpi,
        selectJ === :J, selectJ === :ps ? nbinslist[1] : missing, method, placement,
        useeffn, grid)
end

# Evenly spaced knots from lo to hi, the step and each knot passed through a macro as in
# binsreg.ado: `local stepsize = (hi - lo) / J` and `=lo + stepsize * (i - 1)`.
function es_knots(lo::Float64, hi::Float64, J::Int)
    step = macro_number((hi - lo) / J)
    return [macro_number(lo + step * (i - 1)) for i in 1:J+1]
end
