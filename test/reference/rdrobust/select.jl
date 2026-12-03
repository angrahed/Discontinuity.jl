# rdbwselect: the bandwidth selectors on their own (rdbwselect.ado).
# Ported from the Stata package rdrobust 11.1.1 by Calonico, Cattaneo, Farrell and Titiunik (GPL-3).

"""
    RDBandwidths

The result of [`rdbwselect`](@ref). `h[sel]` and `b[sel]` give each computed selector's main
and bias bandwidths as `(left, right)`; Stata's names work too (`m.h_mserd`, `m.b_msetwo_l`,
...), as do `m.mat_h` and `m.mat_b`, the bandwidths of the selector asked for.
"""
struct RDBandwidths
    depvar::String
    runningvar::String
    fuzzyvar::String
    covs::Vector{String}
    clustvar::String
    c::Float64
    p::Int
    q::Int
    deriv::Int
    kernel::String
    bwselect::String
    vce_select::String
    vce_type::String
    N::Int
    N_l::Int
    N_r::Int
    n_clust::Int
    masspoints_found::Bool
    all::Bool
    selectors::Vector{Symbol}        # in the order Stata prints them
    h::Dict{Symbol,NTuple{2,Float64}}
    b::Dict{Symbol,NTuple{2,Float64}}
end

# Stata's e() names: h_mserd, b_msetwo_l, mat_h, ...
function Base.getproperty(m::RDBandwidths, name::Symbol)
    hasfield(RDBandwidths, name) && return getfield(m, name)
    s = String(name)
    if s in ("mat_h", "mat_b")
        last_ = getfield(m, :selectors)[end]
        return collect(getfield(m, s == "mat_h" ? :h : :b)[last_])
    end
    for (prefix, field) in (("h_", :h), ("b_", :b))
        startswith(s, prefix) || continue
        rest = s[3:end]
        d = getfield(m, field)
        haskey(d, Symbol(rest)) && return d[Symbol(rest)][1]
        if endswith(rest, "_l") || endswith(rest, "_r")
            sel = Symbol(rest[1:end-2])
            haskey(d, sel) && return d[sel][endswith(rest, "_l") ? 1 : 2]
        end
    end
    error("type RDBandwidths has no field $name")
end

"""
    rdbwselect(table, y, x; c = 0, kwargs...)
    rdbwselect(y::AbstractVector, x::AbstractVector; c = 0, kwargs...)

The MSE- and CER-optimal bandwidths of [`rdrobust`](@ref), without the estimates. A port of
Stata's `rdbwselect` 11.1.1; the keywords are those of `rdrobust` that bear on bandwidth
selection (`fuzzy`, `deriv`, `p`, `q`, `covs`, `covs_drop`, `kernel`, `weights`, `bwselect`,
`vce`, `cluster`, `nnmatch`, `scaleregul`, `masspoints`, `bwcheck`, `bwrestrict`,
`stdvars`, `sharpbw`). `all = true` computes every selector.
"""
function rdbwselect(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                    fuzzy = nothing, covs = nothing, cluster = nothing, weights = nothing, kwargs...)
    yv, xv, tv, Z, cv, wv, names = tablecolumns(table, y, x, fuzzy, covs, cluster, weights)
    return rdbwselect_fit(yv, xv, tv, Z, cv, wv, names; kwargs...)
end

function rdbwselect(y::AbstractVector, x::AbstractVector; fuzzy = nothing, covs = nothing, cluster = nothing,
                    weights = nothing, covnames = nothing, kwargs...)
    Z = covariatecolumns(covs)
    zn = Z === nothing ? String[] : covnames === nothing ? ["z$j" for j in eachindex(Z)] : String.(covnames)
    names = (yname = "y", xname = "x", tname = fuzzy === nothing ? "" : "t", znames = zn,
             clname = cluster === nothing ? "" : "cluster", wname = weights === nothing ? "" : "weights")
    return rdbwselect_fit(y, x, fuzzy, Z, cluster, weights, names; kwargs...)
end

const SELECTOR_ORDER = (:mserd, :msetwo, :msesum, :msecomb1, :msecomb2, :cerrd, :certwo, :cersum, :cercomb1, :cercomb2)

function rdbwselect_fit(y, x, fuzzy, Z, cluster, weights, names;
                        c::Real = 0, deriv::Integer = 0, p::Union{Nothing,Integer} = nothing,
                        q::Union{Nothing,Integer} = nothing, covs_drop = :pinv, kernel = :triangular,
                        bwselect = nothing, vce = nothing, nnmatch::Integer = 3, scaleregul::Real = 1,
                        masspoints = :adjust, bwcheck::Integer = 0, bwrestrict::Bool = true, stdvars::Bool = true,
                        sharpbw::Bool = false, all::Bool = false, checks::Bool = true)
    kernel = kernelname(kernel)
    masspoints = masspointsname(masspoints)
    covs_drop = covsdropname(covs_drop)
    vc = vcechoice(vce, cluster !== nothing, names.clname)
    selector = bwselect === nothing ? :mserd : selectorname(bwselect)
    c = Float64(c)
    deriv = Int(deriv)
    p = p === nothing ? (deriv > 0 && q === nothing ? deriv + 1 : 1) : Int(p)
    q = q === nothing ? p + 1 : Int(q)

    inp = rdinput(y, x, fuzzy, Z, cluster, weights, names; covs_drop,
                  sortx = vc.select === :nn || masspoints in (:check, :adjust), nn = vc.select === :nn)
    X = inp.x
    N = length(X)
    N == 0 && fail("no rows without a missing value")
    x_min, x_max = extrema(X)
    if checks
        (c <= x_min || c >= x_max) && fail("c should be set within the range of $(inp.xname)")
        N < 20 && fail("Not enough observations to perform bandwidth calculations")
        (p < 0 || q <= 0 || deriv < 0 || nnmatch <= 0) && fail("p, q, deriv and nnmatch should be positive")
        p >= q && fail("q should be higher than p")
        deriv > p && fail("deriv can not be higher than p")
        bwcheck < 0 && fail("bwcheck must be a non-negative integer (0 = unset)")
    end
    il = leftrows(X, c); ir = rightrows(X, c)
    M0_l = length(unique(X[il])); M0_r = length(unique(X[ir]))
    if min(M0_l, M0_r) < p + 1
        fail("Not enough distinct running-variable values on the $(M0_l < p + 1 ? "left" : "right") side of " *
             "the cutoff ($(min(M0_l, M0_r))) to fit a polynomial of order p = $p.")
    end
    perf_comp = false
    if !isempty(inp.t)
        T_l = inp.t[il]; T_r = inp.t[ir]
        vl = stata_var(T_l); vr = stata_var(T_r)
        if vl == 0 && vr == 0 && abs(sum(T_l) / length(T_l) - sum(T_r) / length(T_r)) < SQRT_EPS
            fail("Fuzzy RD: first-stage variable has no variation and no jump at the cutoff. The fuzzy estimator is not identified.")
        end
        (vl == 0 || vr == 0) && (perf_comp = true)
    end
    covs_drop_coll = size(inp.z, 2) == 0 ? 0 : covs_drop === :invsym ? 1 : covs_drop === :pinv ? 2 : 0
    o = BWOptions(c, p, q, deriv, kernel, vc, Int(nnmatch), Float64(scaleregul), masspoints, Int(bwcheck),
                  bwrestrict, stdvars, covs_drop_coll)
    fams = all ? Set([:two, :sum, :rd]) : families(selector)
    sel = select_bandwidths(inp, o; families = fams, sharp = perf_comp || (sharpbw && !isempty(inp.t)))
    selectors = all ? collect(SELECTOR_ORDER) : [selector]
    g = isempty(inp.cl) ? 0 : length(unique(inp.cl[il])) + length(unique(inp.cl[ir]))
    h = Dict(s => sel.h[s] for s in selectors); b = Dict(s => sel.b[s] for s in selectors)
    return RDBandwidths(inp.yname, inp.xname, inp.tname, inp.znames, inp.clname, c, p, q, deriv,
                        kernellabel(kernel), String(selector), vc.raw, vc.label, N, length(il), length(ir), g,
                        sel.masspoints_found, all, selectors, h, b)
end
