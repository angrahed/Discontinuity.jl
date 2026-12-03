# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata files binsreg.ado,
# binsregselect.ado, binstest.ado and binspwc.ado. GNU General Public License, version 3.
#
# Reading the sample from a table or from vectors, and the options every command shares.

# The estimation sample of a binsreg command, sorted by x (stably, as `sort x, stable`).
struct BinsData
    y::Vector{Float64}
    x::Vector{Float64}
    W::Matrix{Float64}                  # the controls w, one column each
    wt::Weights
    cl::Union{Nothing,Vector{Int}}      # cluster codes, 0 where the cluster is missing
    by::Union{Nothing,Vector{Int}}      # group codes 1, 2, ... in the order of `bylevels`
    bylevels::Vector{Any}
    yname::String
    xname::String
    wnames::Vector{String}
    byname::String
    absorb::Union{Nothing,Absorbed}     # absorb(): the fixed effects reghdfe partials out
end

nobs_(d::BinsData) = length(d.x)

# The rows `rows` of a sample, still sorted by x.
function subset(d::BinsData, rows)
    BinsData(d.y[rows], d.x[rows], d.W[rows, :], d.wt[rows],
             d.cl === nothing ? nothing : d.cl[rows], d.by === nothing ? nothing : d.by[rows],
             d.bylevels, d.yname, d.xname, d.wnames, d.byname,
             d.absorb === nothing ? nothing : d.absorb[rows])
end

# The controls of a vector method: nothing, one vector, a matrix, or a vector of vectors (one
# control each). Missing values stay in: `binsdata` marks their rows out and converts what is
# left. The controls are named w1, w2, ... (the names `at` and a saved grid use).
asmatrix(::Nothing, n) = zeros(n, 0)
asmatrix(m::AbstractMatrix, n) = m
asmatrix(::Union{Symbol,AbstractString}, n) =
    fail("with vectors, w is a vector, a matrix or a vector of vectors, not a column name")
function asmatrix(v::AbstractVector, n)
    v isa AbstractVector{<:AbstractVector} && isempty(v) && return zeros(n, 0)
    if !isempty(v) && all(c -> c isa AbstractVector, v)
        all(c -> length(c) == n, v) || fail("the controls in w differ in length from x ($n)")
        return reduce(hcat, v)
    end
    return reshape(v, :, 1)
end

# The sample of a vector method.
function vectordata(y::AbstractVector, x::AbstractVector, w, weights, weighttype, cluster, by; kw...)
    @nospecialize
    W = asmatrix(w, length(x))
    return binsdata(y, x, W, weights, weighttype, cluster, by; wnames = ["w$j" for j in 1:size(W, 2)], kw...)
end

# One rule for the family, the same as rdrobust's: a cluster column asks for cluster-robust
# inference. `vce` is what the caller passed (`nothing` when nothing), `default` the command's
# variance without clusters. A variance that is not a cluster option, given with a cluster
# column, is replaced with a warning, as rdrobust replaces :nn and :hc1 to :hc3. The result is
# :cluster for every name of the cluster option, else the name as given, in lower case.
const CLUSTER_NAMES = ("cluster", "cl", "clu", "clus", "clust", "cluste", "cr1")
function clustervce(vce, clustered::Bool, default::Symbol; quiet::Bool = false)
    v = vce === nothing ? (clustered ? :cluster : default) : optname(vce, "vce")
    String(v) in CLUSTER_NAMES && return :cluster
    if clustered
        warnif(quiet, "vce = :$v with a cluster column is not a cluster option. Switching to vce = :cluster.")
        return :cluster
    end
    return v
end

# Marks Stata's sample (rows with y, x, w, the weight and the group all present, and a positive
# weight), and sorts it by x. The function is not compiled again for each type of column: the
# passes over the rows are in small functions that are (present!, floats, doubles, the codes).
function binsdata(y::AbstractVector, x::AbstractVector, W::AbstractVecOrMat, weights, weighttype,
                  cluster, by; yname = "y", xname = "x", wnames = String[], byname = "by",
                  needy::Bool = true, absorb = nothing, absorbnames = String[])
    @nospecialize
    n = length(x)
    keep = fill(true, n)
    needy && present!(keep, y)
    present!(keep, x)
    Wm = W isa AbstractVector ? reshape(W, :, 1) : W
    size(Wm, 1) == n || size(Wm, 2) == 0 || fail("w has $(size(Wm, 1)) rows and x has $n")
    for j in axes(Wm, 2)
        present!(keep, view(Wm, :, j))
    end
    weights === nothing || present!(keep, weights)
    by === nothing || present!(keep, by)
    cluster === nothing || length(cluster) == n || fail("the cluster column has $(length(cluster)) rows and x has $n")
    weights === nothing || positiveweights!(keep, weights)
    any(keep) || fail("no observations")
    xs = try
        floats(x, keep)
    catch e
        e isa DiscontinuityError ? fail("$xname: " * e.msg) : rethrow()
    end
    order = sortperm(xs)                 # stable, as `sort x, stable`: ties keep the order of the rows
    rows = findall(keep)[order]
    yv = needy ? doubles(y, rows, String(yname)) : zeros(length(rows))
    Wv = Matrix{Float64}(undef, length(rows), size(Wm, 2))
    for j in axes(Wm, 2)
        Wv[:, j] = doubles(view(Wm, :, j), rows, j <= length(wnames) ? String(wnames[j]) : "control $j")
    end
    wt = Weights()
    if weights !== nothing
        kind = weightkind(weighttype)
        wv = doubles(weights, rows, "the weights")
        kind === :fweight && any(v -> v != round(v), wv) && fail("frequency weights must be whole numbers")
        wt = Weights(kind, wv)
    end
    cl = cluster === nothing ? nothing : clustercodes(collect(cluster)[rows])
    bycodes, levels = by === nothing ? (nothing, Any[]) : groupcodes(by, rows)
    # Absorbed variables do not mark the sample out (binsreg.ado leaves them to reghdfe, which
    # drops the rows where one is missing).
    ab = nothing
    if absorb !== nothing
        cols = absorbcolumns(absorb, n)
        names_ = isempty(absorbnames) ? ["absorb$j" for j in eachindex(cols)] : collect(String.(absorbnames))
        ab = Absorbed(Vector{Int}[absorbcodes(c[rows]) for c in cols], names_)
    end
    return BinsData(yv, xs[order], Wv, wt, cl, bycodes, levels, String(yname), String(xname),
                    collect(String.(wnames)), String(byname), ab)
end

# Rows with a zero weight leave the sample; a negative weight is an error.
function positiveweights!(keep::Vector{Bool}, weights::AbstractVector)
    for i in eachindex(keep, weights)
        keep[i] || continue
        wi = weights[i]
        wi isa Real || fail("the weights hold a value of type $(typeof(wi)) where a number is needed")
        wi < 0 && fail("negative weights are not allowed")
        wi == 0 && (keep[i] = false)
    end
    return keep
end

# The groups of by(): codes 1, 2, ... in ascending order of the values, and the values.
function groupcodes(by::AbstractVector, rows::Vector{Int})
    bv = collect(by)[rows]
    levels = sort!(unique(bv))
    lookup = Dict(l => k for (k, l) in enumerate(levels))
    return Int[lookup[v] for v in bv], Any[l for l in levels]
end

# The rows `rows` of a column of numbers, as doubles; a value that is not a number is an error
# that names the column.
function doubles(v::AbstractVector, rows::AbstractVector{Int}, name::AbstractString)
    out = Vector{Float64}(undef, length(rows))
    for (k, i) in enumerate(rows)
        a = v[i]
        a isa Real || fail("$name holds a value of type $(typeof(a)) where a number is needed")
        out[k] = a
    end
    return out
end

# absorb() given as one column, several (a vector of columns) or a matrix.
function absorbcolumns(a, n::Int)
    cols = a isa AbstractMatrix ? [view(a, :, j) for j in axes(a, 2)] :
           (a isa AbstractVector && !isempty(a) && first(a) isa AbstractVector) ? collect(a) : [a]
    all(c -> length(c) == n, cols) || fail("absorb() columns have a different length from x ($n)")
    return cols
end

# The same from a table and column names.
function binsdata(table, y, x; w = nothing, weights = nothing, weighttype = :aweight,
                  cluster = nothing, by = nothing, needy::Bool = true, absorb = nothing)
    @nospecialize
    cols(names) = names isa Union{Symbol,AbstractString} ? [names] : collect(names)
    wnames = w === nothing ? String[] : String.(cols(w))
    n = length(column(table, x))
    W = isempty(wnames) ? zeros(n, 0) : hcat([collect(column(table, c)) for c in wnames]...)
    return binsdata(needy ? column(table, y) : zeros(n), column(table, x), W,
                    weights === nothing ? nothing : column(table, weights), weighttype,
                    cluster === nothing ? nothing : column(table, cluster),
                    by === nothing ? nothing : column(table, by);
                    yname = String(Symbol(y)), xname = String(Symbol(x)), wnames,
                    byname = by === nothing ? "by" : String(Symbol(by)), needy,
                    absorb = absorb === nothing ? nothing : [column(table, a) for a in cols(absorb)],
                    absorbnames = absorb === nothing ? String[] : String.(Symbol.(cols(absorb))))
end

# ----------------------------------------------------------------------------------------
# Options

# masspoints(): whether to count distinct values (massadj) and check bins for them (localcheck).
function masspointflags(m)
    s = optname(m, "masspoints")
    s in (:on, :default, Symbol("")) && return (massadj = true, localcheck = true, veryfew = false)
    s === :off && return (massadj = false, localcheck = false, veryfew = false)
    s === :noadjust && return (massadj = false, localcheck = true, veryfew = false)
    s === :nolocalcheck && return (massadj = true, localcheck = false, veryfew = false)
    s === :veryfew && return (massadj = false, localcheck = false, veryfew = true)
    fail("masspoints = :$m is not one of :on, :off, :noadjust, :nolocalcheck and :veryfew")
end

# The keywords a command was called with, read without compiling anything for their types: the
# commands take keywords of any type (a degree as a number, a tuple or a Bool; a level as 95 or
# 95.0), and a keyword function is compiled again for each combination of them, which for
# thirty keywords costs a tenth of a second a time. `defaults` names every keyword the command
# takes, with its default. A keyword it does not take is the MethodError Julia raises for one.
function keywords(@nospecialize(f), @nospecialize(kw::NamedTuple), defaults::NamedTuple)
    given = Dict{Symbol,Any}()
    for k in keys(defaults)
        given[k] = defaults[k]
    end
    for i in 1:nfields(kw)
        k = fieldname(typeof(kw), i)
        haskey(given, k) || throw(MethodError(Core.kwcall, (NamedTuple{(k,)}((getfield(kw, i),)), f)))
        given[k] = getfield(kw, i)
    end
    return given
end

# A keyword that takes a whole number, a Bool or a real number, as its type annotation would
# have required.
function wholekeyword(given::Dict{Symbol,Any}, k::Symbol)
    v = given[k]
    v isa Integer || fail("$k takes a whole number, not a value of type $(typeof(v))")
    return Int(v)
end
function flagkeyword(given::Dict{Symbol,Any}, k::Symbol)
    v = given[k]
    v isa Bool || fail("$k takes true or false, not a value of type $(typeof(v))")
    return v
end
function rngkeyword(given::Dict{Symbol,Any})
    rng = given[:rng]
    rng === nothing && (rng = Random.default_rng())
    rng isa AbstractRNG || fail("rng takes a random-number generator, not a value of type $(typeof(rng))")
    return haskey(given, :simsseed) ? simrng(given[:simsseed], rng) : rng
end

# masspoints() by its one name (:on for the default).
function masspointname(m)
    masspointflags(m)
    s = optname(m, "masspoints")
    return s in (:default, Symbol("")) ? :on : s
end

# The numbers of an option given as one number or as a collection, as a vector.
numbers(::Type{T}, v) where {T} = v isa Number ? T[T(v)] : vec(T[T(a) for a in v])

# The name an option was given as a symbol or a string, in lower case.
optname(v::Union{Symbol,AbstractString}, what) = Symbol(lowercase(String(v)))
optname(v, what) = fail("$what = $(repr(v)) is not a name")

# binspos(): :qs, :es, or inner knots.
function binsposname(b)
    b isa Union{AbstractVector,Tuple} && return :user
    s = optname(b, "binspos")
    s in (:qs, :es) && return s
    fail("binspos = :$b is not one of :qs, :es or a vector of inner knots")
end

# The inner knots of binspos(), which Stata reads as an ascending list of numbers.
function userknots(b)
    kn = try
        numbers(Float64, b)
    catch
        fail("Numeric list incorrectly specified in binspos().")
    end
    (isempty(kn) || !all(isfinite, kn) || any(i -> kn[i] <= kn[i-1], 2:length(kn))) &&
        fail("Numeric list incorrectly specified in binspos(): the inner knots must be ascending.")
    return kn
end

function methodname(m)
    s = optname(m, "binsmethod")
    s in (:dpi, :rot) && return s
    fail("binsmethod = :$m is not one of :dpi and :rot")
end

# A list of whole numbers given as nothing, a number or a vector, sorted as `numlist, sort`.
intlist(::Nothing) = Int[]
intlist(v::Integer) = [Int(v)]
intlist(v) = sort!(Int.(collect(v)))

# The same for an option whose absence matters (nbins, pselect, sselect): `nothing` stays, and
# a negative number is the syntax error it is in Stata.
function intoption(v, what::String)
    v === nothing && return nothing
    out = try
        intlist(v)
    catch
        fail("$what takes whole numbers")
    end
    any(<(0), out) && fail("$what takes numbers that are not negative")
    return out
end

# A degree and smoothness as given, p and then s (not sorted): none, one or two whole numbers.
function psvalues(v, what::String)
    out = try
        numbers(Int, v)
    catch
        fail("$what takes a degree and a smoothness, whole numbers")
    end
    (length(out) > 2 || any(<(0), out)) && fail("$what takes at most two numbers, none negative")
    return out
end

# One whole number, or nothing.
intornothing(v, what::String) = v === nothing ? nothing :
    v isa Real && !(v isa Bool) && isinteger(v) && v >= 0 ? Int(v) : fail("$what takes a whole number that is not negative")

# randcut(): a share between 0 and 1, or nothing.
function randcutoption(v)
    v === nothing && return nothing
    (v isa Real && 0 <= v <= 1) || fail("randcut() takes a number between 0 and 1")
    return Float64(v)
end

# at(): where the controls are held. :mean, :median, a number (every control at that number;
# Stata's at(0) is the one it takes), one number per control, or values by control name.
const AtSpec = Union{Nothing,Symbol,Float64,Vector{Float64},Dict{Symbol,Float64}}
function atoption(at)::AtSpec
    at === nothing && return nothing
    if at isa Union{Symbol,AbstractString}
        s = optname(at, "at")
        s in (:mean, :median) && return s
        fail("at = :$at is not :mean, :median, a number, a vector or values by name")
    end
    at isa Real && return isfinite(at) ? Float64(at) : fail("at takes finite numbers")
    if at isa Union{NamedTuple,AbstractDict}
        return Dict{Symbol,Float64}(Symbol(k) => Float64(v) for (k, v) in pairs(at))
    end
    v = try
        numbers(Float64, at)
    catch
        fail("at is :mean, :median, a number, a vector of numbers or values by name")
    end
    all(isfinite, v) || fail("at takes finite numbers")
    return v
end

# dfcheck = (n1, n2).
function dfchecks(d)
    v = intlist(d)
    length(v) == 1 && return (v[1], 30)
    length(v) == 2 || fail("dfcheck takes two numbers")
    return (Int(collect(d)[1]), Int(collect(d)[2]))
end

# The random-number generator of a simulation: seeded by simsseed if given.
simrng(seed, rng) = seed === nothing ? rng : Random.Xoshiro(seed)

# Stata's warnings go through @warn unless the caller is quiet.
warnif(quiet::Bool, msg) = quiet || @warn msg
