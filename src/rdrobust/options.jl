# Reading and checking the input of rdrobust, rdbwselect and rdplot: the columns, the rows
# Stata drops, the options and their defaults (rdrobust.ado, lines 31 to 480).

# The data of a fit, after the rows with a missing value are dropped and, where Stata sorts
# by the running variable, sorted as it sorts.
struct RDInput
    y::Vector{Float64}
    x::Vector{Float64}
    t::Vector{Float64}               # treatment of a fuzzy design; empty in a sharp one
    z::Matrix{Float64}               # covariates; no columns without them
    cl::Vector{Int}                  # cluster codes; empty without clusters
    w::Vector{Float64}               # weights; empty without them
    dups::Vector{Int}                # rows sharing each row's x (for nearest neighbours)
    dupsid::Vector{Int}              # the row's place among them
    rows::Vector{Int}                # each row's place in the input
    yname::String
    xname::String
    tname::String
    znames::Vector{String}
    clname::String
    wname::String
end

# The columns of a table as the vector method takes them.
function tablecolumns(table, y, x, fuzzy, covs, cluster, weights)
    getc(n) = n === nothing ? nothing : column(table, n)
    zs = covs === nothing ? nothing : (covs isa Union{Symbol,AbstractString} ? [covs] : collect(covs))
    Z = zs === nothing ? nothing : [column(table, n) for n in zs]
    names = (yname = String(Symbol(y)), xname = String(Symbol(x)),
             tname = fuzzy === nothing ? "" : String(Symbol(fuzzy)),
             znames = zs === nothing ? String[] : [String(Symbol(n)) for n in zs],
             clname = cluster === nothing ? "" : String(Symbol(cluster)),
             wname = weights === nothing ? "" : String(Symbol(weights)))
    return column(table, y), column(table, x), getc(fuzzy), Z, getc(cluster), getc(weights), names
end

# Covariates given to the vector method: a vector, a matrix or a vector of vectors.
covariatecolumns(::Nothing) = nothing
covariatecolumns(z::AbstractMatrix) = [z[:, j] for j in axes(z, 2)]
covariatecolumns(z::AbstractVector{<:AbstractVector}) = collect(z)
covariatecolumns(z::AbstractVector) = [z]

# Drops the rows Stata drops, removes collinear covariates and sorts by x where Stata sorts.
function rdinput(y, x, fuzzy, Z, cluster, weights, names; covs_drop::Symbol, sortx::Bool, nn::Bool)
    n = length(x)
    length(y) == n || fail("y and x differ in length ($(length(y)) and $n)")
    keep = fill(true, n)
    present!(keep, y); present!(keep, x)
    fuzzy === nothing || present!(keep, fuzzy)
    cluster === nothing || present!(keep, cluster)
    Z === nothing || foreach(z -> present!(keep, z), Z)
    if weights !== nothing
        present!(keep, weights)
        for i in eachindex(keep, weights)
            keep[i] && weights[i] <= 0 && (keep[i] = false)
        end
    end
    yv = floats(y, keep); xv = floats(x, keep)
    tv = fuzzy === nothing ? Float64[] : floats(fuzzy, keep)
    zv = Z === nothing ? zeros(length(xv), 0) : reduce(hcat, [floats(z, keep) for z in Z]; init = zeros(length(xv), 0))
    cv = cluster === nothing ? Int[] : codes(cluster, keep)
    wv = weights === nothing ? Float64[] : floats(weights, keep)
    znames = copy(names.znames)
    if size(zv, 2) > 0 && covs_drop !== :off
        kept = noncollinear(zv)
        if length(kept) < size(zv, 2)
            @warn "Multicollinearity issue detected in covs. Redundant covariates were removed: " *
                  join(znames[setdiff(1:size(zv, 2), kept)], ", ") * "."
            zv = zv[:, kept]
            znames = znames[kept]
        end
    end
    dups = Int[]; dupsid = Int[]
    rows = findall(keep)
    if sortx
        perm = sortperm(xv)                                   # stable, as Stata's sort, stable
        rows = rows[perm]
        yv = yv[perm]; xv = xv[perm]
        isempty(tv) || (tv = tv[perm])
        zv = zv[perm, :]
        isempty(cv) || (cv = cv[perm])
        isempty(wv) || (wv = wv[perm])
        if nn
            dups, dupsid = tiecounts(xv)
        end
    end
    return RDInput(yv, xv, tv, zv, cv, wv, dups, dupsid, rows, names.yname, names.xname, names.tname, znames,
                   names.clname, names.wname)
end

# by x: gen dups = _N, dupsid = _n, on sorted x.
function tiecounts(x::Vector{Float64})
    n = length(x)
    dups = Vector{Int}(undef, n); dupsid = Vector{Int}(undef, n)
    i = 1
    while i <= n
        j = i
        while j < n && x[j+1] == x[i]
            j += 1
        end
        for k in i:j
            dups[k] = j - i + 1
            dupsid[k] = k - i + 1
        end
        i = j + 1
    end
    return dups, dupsid
end

# The covariates `_rmcoll` keeps: in order, each that is not collinear with the constant and
# the covariates kept before it.
function noncollinear(Z::Matrix{Float64})
    Zc = Z .- sum(Z; dims = 1) ./ size(Z, 1)
    A = Zc' * Zc
    kept = Int[]
    for k in axes(A, 1)
        d0 = A[k, k]
        d0 > 0 || continue
        r = isempty(kept) ? d0 : d0 - dot(A[kept, k], A[kept, kept] \ A[kept, k])
        r > 1e-13 * d0 && push!(kept, k)
    end
    return kept
end

# The kernel's name in the output.
kernellabel(k::Symbol) = k === :epanechnikov ? "Epanechnikov" : k === :uniform ? "Uniform" : "Triangular"

const SELECTORS = (:mserd, :msetwo, :msesum, :msecomb1, :msecomb2, :cerrd, :certwo, :cersum, :cercomb1, :cercomb2)

function selectorname(bw)
    s = Symbol(lowercase(String(bw)))
    s in (:cct, :ik, :cv) && fail("bwselect = :$bw has been deprecated; the selectors are $(join(SELECTORS, ", "))")
    s in SELECTORS || fail("bwselect = :$bw is not one of $(join(SELECTORS, ", "))")
    return s
end

# A bandwidth given as one number or as (left, right).
function sides(h, name)
    h === nothing && return nothing
    if h isa Real
        return (Float64(h), Float64(h))
    elseif (h isa Tuple || h isa AbstractVector) && length(h) == 2
        return (Float64(h[1]), Float64(h[2]))
    end
    fail("$name takes a number or two, (left, right)")
end

function masspointsname(m)
    s = Symbol(lowercase(String(m)))
    s in (:adjust, :check, :off) || fail("masspoints = :$m is not one of :adjust, :check and :off")
    return s
end

function covsdropname(m)
    s = Symbol(lowercase(String(m)))
    s in (:pinv, :invsym, :off) || fail("covs_drop = :$m is not one of :pinv, :invsym and :off")
    return s
end
