# The running variable laid out once for the manipulation test: sorted, centred at the cutoff,
# so that the rows within bandwidths (hl, hr) are one range of positions, found by bisection,
# with the left side before position nneg + 1. Runs of equal values (mass points) are found
# by comparing neighbours where a pass needs them.

struct DensitySample
    xs::Vector{Float64}       # the running variable, sorted
    X::Vector{Float64}        # xs .- c, at the precision of the data, sorted
    c::Float64
    N::Int
    Nl::Int                   # observations below the cutoff, xs < c
    Nr::Int
    nneg::Int                 # X < 0: the left side of the fits
    repeated::Bool            # whether any value occurs more than once
    runs_l::Int               # distinct values below the cutoff and at or above it
    runs_r::Int
end

function DensitySample(xs::Vector{Float64}, c::Float64, precision::Symbol)
    xs = issorted(xs) ? xs : sort(xs)
    X = stata_store(xs .- c, precision)
    N = length(X)
    Nl = searchsortedfirst(xs, c; lt = <) - 1          # `<`, as Stata compares: -0.0 is not below 0.0
    nneg = searchsortedfirst(X, 0.0; lt = <) - 1
    runs_l = runs_r = 0
    @inbounds for i in 1:N
        (i == 1 || X[i] != X[i-1]) || continue
        X[i] < 0 ? (runs_l += 1) : (runs_r += 1)
    end
    return DensitySample(xs, X, c, N, Nl, N - Nl, nneg, runs_l + runs_r < N, runs_l, runs_r)
end

# The positions within the bandwidths, -hl <= X <= hr.
window(S::DensitySample, hl::Real, hr::Real) =
    (searchsortedfirst(S.X, -Float64(hl); lt = <), searchsortedlast(S.X, Float64(hr); lt = <))

# The last position of the run of equal values that starts at i, and the first of the run that
# ends at i.
@inline function runend(X::Vector{Float64}, i::Int, stop::Int)
    j = i
    @inbounds while j < stop && X[j+1] == X[i]
        j += 1
    end
    return j
end
@inline function runstart(X::Vector{Float64}, i::Int, start::Int)
    j = i
    @inbounds while j > start && X[j-1] == X[i]
        j -= 1
    end
    return j
end

# The distance from the cutoff of the k-th observation on the left (counting from the cutoff)
# and on the right, or of the k-th distinct value; k is cut to the number there is.
function leftdistance(S::DensitySample, k::Int, distinct::Bool)
    distinct || return abs(S.X[S.Nl-min(k, S.Nl)+1])
    i = S.Nl
    for _ in 2:min(k, S.runs_l)
        i = runstart(S.X, i, 1) - 1
    end
    return abs(S.X[i])
end
function rightdistance(S::DensitySample, k::Int, distinct::Bool)
    distinct || return S.X[S.Nl+min(k, S.Nr)]
    i = S.Nl + 1
    for _ in 2:min(k, S.runs_r)
        i = runend(S.X, i, S.N) + 1
    end
    return S.X[i]
end
