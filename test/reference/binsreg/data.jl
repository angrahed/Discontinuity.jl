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
end

nobs_(d::BinsData) = length(d.x)

# The rows `rows` of a sample, still sorted by x.
function subset(d::BinsData, rows)
    BinsData(d.y[rows], d.x[rows], d.W[rows, :], d.wt[rows],
             d.cl === nothing ? nothing : d.cl[rows], d.by === nothing ? nothing : d.by[rows],
             d.bylevels, d.yname, d.xname, d.wnames, d.byname)
end

# A column or set of columns given as a table's column name(s), or as vectors and matrices.
asmatrix(::Nothing, n) = zeros(n, 0)
asmatrix(v::AbstractVector{<:Real}, n) = reshape(Float64.(v), :, 1)
asmatrix(m::AbstractMatrix, n) = m

# Marks Stata's sample (rows with y, x, w, the weight and the group all present, and a positive
# weight), and sorts it by x.
function binsdata(y::AbstractVector, x::AbstractVector, W::AbstractVecOrMat, weights, weighttype,
                  cluster, by; yname = "y", xname = "x", wnames = String[], byname = "by",
                  needy::Bool = true)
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
    if weights !== nothing
        for i in 1:n
            keep[i] || continue
            weights[i] < 0 && fail("negative weights are not allowed")
            weights[i] == 0 && (keep[i] = false)
        end
    end
    any(keep) || fail("no observations")
    xs = floats(x, keep)
    order = sortperm(xs; alg = MergeSort)
    rows = findall(keep)[order]
    yv = needy ? Float64.(y[rows]) : zeros(length(rows))
    Wv = size(Wm, 2) == 0 ? zeros(length(rows), 0) : Float64.(Wm[rows, :])
    wt = Weights()
    if weights !== nothing
        kind = weightkind(weighttype)
        wv = Float64.(weights[rows])
        kind === :fweight && any(v -> v != round(v), wv) && fail("frequency weights must be whole numbers")
        wt = Weights(kind, wv)
    end
    cl = cluster === nothing ? nothing : clustercodes(collect(cluster)[rows])
    bycodes, levels = nothing, Any[]
    if by !== nothing
        bv = collect(by)[rows]
        levels = sort!(unique(bv))
        lookup = Dict(l => k for (k, l) in enumerate(levels))
        bycodes = [lookup[v] for v in bv]
    end
    return BinsData(yv, xs[order], Wv, wt, cl, bycodes, levels, yname, xname, collect(String.(wnames)), byname)
end

# The same from a table and column names.
function binsdata(table, y, x; w = nothing, weights = nothing, weighttype = :aweight,
                  cluster = nothing, by = nothing, needy::Bool = true)
    cols(names) = names isa Union{Symbol,AbstractString} ? [names] : collect(names)
    wnames = w === nothing ? String[] : String.(cols(w))
    n = length(column(table, x))
    W = isempty(wnames) ? zeros(n, 0) : hcat([collect(column(table, c)) for c in wnames]...)
    return binsdata(needy ? column(table, y) : zeros(n), column(table, x), W,
                    weights === nothing ? nothing : column(table, weights), weighttype,
                    cluster === nothing ? nothing : column(table, cluster),
                    by === nothing ? nothing : column(table, by);
                    yname = String(Symbol(y)), xname = String(Symbol(x)), wnames,
                    byname = by === nothing ? "by" : String(Symbol(by)), needy)
end

# ----------------------------------------------------------------------------------------
# Options

# masspoints(): whether to count distinct values (massadj) and check bins for them (localcheck).
function masspointflags(m)
    s = Symbol(lowercase(String(m)))
    s in (:on, :default, Symbol("")) && return (massadj = true, localcheck = true, veryfew = false)
    s === :off && return (massadj = false, localcheck = false, veryfew = false)
    s === :noadjust && return (massadj = false, localcheck = true, veryfew = false)
    s === :nolocalcheck && return (massadj = true, localcheck = false, veryfew = false)
    s === :veryfew && return (massadj = false, localcheck = false, veryfew = true)
    fail("masspoints = :$m is not one of :on, :off, :noadjust, :nolocalcheck and :veryfew")
end

function binsposname(b)
    b isa AbstractVector && return :user
    s = Symbol(lowercase(String(b)))
    s in (:qs, :es) && return s
    fail("binspos = :$b is not one of :qs, :es or a vector of inner knots")
end

function methodname(m)
    s = Symbol(lowercase(String(m)))
    s in (:dpi, :rot) && return s
    fail("binsmethod = :$m is not one of :dpi and :rot")
end

# A list of whole numbers given as nothing, a number or a vector, sorted as `numlist, sort`.
intlist(::Nothing) = Int[]
intlist(v::Integer) = [Int(v)]
intlist(v) = sort!(Int.(collect(v)))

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
