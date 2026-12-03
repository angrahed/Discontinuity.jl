# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata files binsreg.ado,
# binsregselect.ado, binsreg_pctile.ado and binsreg_irecode.ado. GNU General Public License,
# version 3.
#
# What binsreg's ado-files take from Stata itself: numbers passed through macros, `_pctile`,
# `irecode()`, `summarize` and `tabstat` statistics, and `regress` with its weights and
# variance estimators.

# ----------------------------------------------------------------------------------------
# Numbers passed through macros

# `local m = exp` writes a number into a macro as text: up to 16 significant digits and 16
# decimal places, and 12 significant digits in exponential notation below 1e-5 and from 1e16
# on. The ado-files pass bin widths, knots, critical values and IMSE terms this way, so the
# number Stata goes on to use is the one read back from that text.
#
# Stata does not round the exact value to 16 digits: its text is the value rounded to 19
# significant digits and those rounded half up to 16, so 1.05698532599486449968 becomes
# 1.056985325994865. Of 30,000 numbers written by Stata 19 the rule gives every one; rounding
# the exact value misses 9, each a knot that could move an observation to the next bin. In
# exponential notation the 12 digits are those of the exact value (30,000 of 30,000).
function macro_number(x::Real)
    x = Float64(x)
    (x == 0 || !isfinite(x)) && return x
    a = abs(x)
    (a < 1e-5 || a >= 1e16) && return parse(Float64, @sprintf("%.11e", x))
    text = @sprintf("%.18e", a)                         # d.dddddddddddddddddde+XX: 19 digits
    e = parse(Int, SubString(text, 22))
    digits = e >= 0 ? 16 : min(16, 17 + e)
    head = parse(Int, text[1:1] * SubString(text, 3, digits + 1))        # the first `digits` digits
    text[digits+2] >= '5' && (head += 1)
    return copysign(parse(Float64, string(head, "e", e - digits + 1)), x)
end

# Stata's missing value where an integer may be missing (a number of bins, a degree).
const MaybeInt = Union{Int,Missing}

# a^b, missing (NaN) where Stata's power of a negative number to a fraction is missing.
stata_pow(a::Real, b::Real) = a < 0 && !isinteger(b) ? NaN : Float64(a)^b

# ceil() as Stata applies it to a missing or non-finite number.
stata_ceil(x::Real) = isfinite(x) ? Int(ceil(x)) : missing

# i! / (i - d)!, the factor a d-th derivative puts on x^i, as a double: Stata computes in
# doubles, and whole-number factorials overflow from 21! on.
derivfactor(i::Integer, d::Integer) = prod(Float64(i - t) for t in 0:d-1; init = 1.0)

# ----------------------------------------------------------------------------------------
# Weights

# A sample's weights as Stata knows them: none, or frequency, analytic or sampling weights.
struct Weights
    kind::Symbol                 # :none, :fweight, :aweight or :pweight
    w::Vector{Float64}           # empty without weights
end
Weights() = Weights(:none, Float64[])
hasweights(wt::Weights) = wt.kind !== :none
Base.getindex(wt::Weights, rows) = hasweights(wt) ? Weights(wt.kind, wt.w[rows]) : wt

function weightkind(t::Union{Symbol,AbstractString})
    s = lowercase(String(t))
    s in ("fweight", "fweights", "fw") && return :fweight
    s in ("aweight", "aweights", "aw") && return :aweight
    s in ("pweight", "pweights", "pw") && return :pweight
    fail("weighttype = :$t is not one of :fweight, :aweight and :pweight")
end

# The sample size `summarize` reports: the sum of frequency weights, else the rows.
wsize(wt::Weights, n::Int) = wt.kind === :fweight ? sum(wt.w) : Float64(n)

# `summarize x [aw = w], meanonly`: the mean, weighted if weights are given (frequency and
# sampling weights give the same mean).
wmean(x::AbstractVector{Float64}, wt::Weights) =
    hasweights(wt) ? sum(wt.w .* x) / sum(wt.w) : sum(x) / length(x)

# `summarize x [wt]`: mean and standard deviation. Analytic and sampling weights are scaled
# to sum to the number of rows, frequency weights count as rows.
function wmeansd(x::AbstractVector{Float64}, wt::Weights)
    n = length(x)
    if !hasweights(wt)
        m = sum(x) / n
        return m, sqrt(sum(abs2, x .- m) / (n - 1))
    end
    W = sum(wt.w)
    m = sum(wt.w .* x) / W
    ss = sum(wt.w .* abs2.(x .- m))
    return wt.kind === :fweight ? (m, sqrt(ss / (W - 1))) : (m, sqrt(ss * n / W / (n - 1)))
end

# ----------------------------------------------------------------------------------------
# Percentiles

# The p-th percentile of sorted data, with P = W k / nq the target cumulative weight: the
# mean of the i-th and next value where the cumulative weight hits P exactly, else the
# first value whose cumulative weight passes it ([R] summarize, Methods and formulas).
# Without weights each row weighs one, so P is exact whenever W k / nq is a whole number,
# as in Stata.
function cumpctile(xs::AbstractVector{Float64}, ws::Union{Nothing,AbstractVector{Float64}}, P::Float64)
    n = length(xs)
    c = 0.0
    for i in 1:n
        c += ws === nothing ? 1.0 : ws[i]
        if c >= P
            return c == P && i < n ? (xs[i] + xs[i+1]) / 2 : xs[i]
        end
    end
    return xs[n]
end

# binsreg_pctile: `_pctile x [wt], nq(nq)`, the nq - 1 inner quantiles of x, from data sorted
# by x. Frequency, analytic and sampling weights all enter as cumulative weights.
function binsreg_pctile(xs::AbstractVector{Float64}, wt::Weights, nq::Int)
    ws = hasweights(wt) ? wt.w : nothing
    n = length(xs)
    W = ws === nothing ? Float64(n) : sum(ws)
    # One pass for all of them: the targets rise with k, and so does the row where the
    # cumulative weight first reaches each (cumpctile's rule, the sums taken in the same order).
    out = Vector{Float64}(undef, max(nq - 1, 0))
    i, c = 1, (n == 0 ? 0.0 : ws === nothing ? 1.0 : ws[1])
    for k in 1:nq-1
        P = W * k / nq
        while c < P && i < n
            i += 1
            c += ws === nothing ? 1.0 : ws[i]
        end
        out[k] = c >= P ? (c == P && i < n ? (xs[i] + xs[i+1]) / 2 : xs[i]) : xs[n]
    end
    return out
end

# `tabstat x [aw = w], stat(median)`, from unsorted data.
function wmedian(x::AbstractVector{Float64}, wt::Weights)
    o = sortperm(x)
    xs = x[o]
    hasweights(wt) || return stata_pctile(xs, 50)
    ws = wt.w[o]
    return cumpctile(xs, ws, sum(ws) * 50 / 100)
end

# ----------------------------------------------------------------------------------------
# Bins

# binsreg_irecode: the bin of each x, 1 + the number of inner knots strictly below x, which is
# `1 + irecode(x, k2, ..., k_{J})`. The knots pass through macros first, with two exceptions
# in binsreg_irecode.ado. With two bins the one inner knot is read from the matrix, at full
# precision. And irecode() takes 249 arguments at most, so the ado-file works in runs of 248
# knots: at the knot that starts each later run (the 249th, the 497th, ...) it first sets
# aside the rows above the knot itself, then gives those not above the knot's macro text the
# bin below. A row is therefore above such a knot when it is above both numbers.
function irecode_bins(x::AbstractVector{Float64}, knots::AbstractVector{Float64})
    inner = irecode_knots(knots)
    out = Vector{Int}(undef, length(x))
    if issorted(x) && issorted(inner)
        # The sample is sorted by x: one pass over the rows and the knots together.
        j = 1
        @inbounds for i in eachindex(x)
            while j <= length(inner) && inner[j] < x[i]
                j += 1
            end
            out[i] = j
        end
    else
        @inbounds for i in eachindex(x)
            out[i] = searchsortedfirst(inner, x[i])
        end
    end
    return out
end

function irecode_knots(knots::AbstractVector{Float64})
    inner = knots[2:end-1]
    length(inner) == 1 && return inner
    for j in eachindex(inner)
        m = macro_number(inner[j])
        inner[j] = j > 1 && (j - 1) % 248 == 0 ? max(inner[j], m) : m
    end
    return inner
end

# The distinct values in ascending order, as Mata's uniqrows() and `tab, matrow()` give them:
# -0.0 and 0.0 are one value in Stata.
uniqsorted(v::AbstractVector{Float64}) = sort!(unique(v .+ 0.0))

# The number of distinct values of sorted data (binsreg_uniq with one bin).
ndistinct(xs::AbstractVector{<:Real}) = isempty(xs) ? 0 : 1 + count(i -> xs[i] != xs[i-1], 2:length(xs))

# Whether any of bins 1, ..., nbins holds no row, from the bins of data sorted by x.
emptybins(xcat::AbstractVector{Int}, nbins::Int) = ndistinct(xcat) != nbins
const EMPTYBINS = "There are empty bins, and masspoints = :off (or :nolocalcheck) skips the check that " *
                  "would turn the fits off. Specify a smaller number of bins, or leave the check on."

# binsreg_uniq: the fewest distinct x values in any bin, from data sorted by x, and the row
# where each bin ends. Mata finds the bins' ends where the bin number changes, so it needs
# every bin to be non-empty; the callers check that first.
function binsreg_uniq(xs::AbstractVector{Float64}, xcat::AbstractVector{Int}, nbins::Int)
    n = length(xs)
    edges = nbins == 1 ? [0, n] : [0; findall(i -> xcat[i] != xcat[i+1], 1:n-1); n]
    fewest = typemax(Int)
    for j in 1:nbins
        lo, hi = edges[j] + 1, edges[j+1]
        fewest = min(fewest, hi - lo == 0 ? 1 : ndistinct(view(xs, lo:hi)))
    end
    return fewest, edges
end

# binsreg_bincount: the observations in each bin, or at each mass point when the knots are
# the distinct values of x.
function bincount(x::AbstractVector{Float64}, xcat, nbins::Int, knots::AbstractVector{Float64})
    xcat === nothing && return [count(==(knots[i]), x) for i in 1:nbins]
    out = zeros(Int, nbins)
    for c in xcat
        1 <= c <= nbins && (out[c] += 1)
    end
    return out
end

# The distinct values of a cluster column. Mata's uniqrows() counts a missing value as one
# more value, and so does binsreg.
function nclusters(cl::AbstractVector{Int})
    return length(unique(cl))
end

# ----------------------------------------------------------------------------------------
# Mata's invsym() and Stata's regress

# Which columns Mata's invsym() keeps: it sweeps the columns in the order given and drops
# one whose pivot (its variance left after the columns kept before it) is not above 1e-13 of
# its diagonal. The inverse itself is taken from the kept block by Cholesky, rows and columns
# of dropped ones zero, as in invsym().
function invsym(A::AbstractMatrix{Float64}; order = 1:size(A, 1))
    k = size(A, 1)
    S = Matrix{Float64}(A)
    kept = falses(k)
    for j in order
        piv = S[j, j]
        if !(piv > 1e-13 * abs(A[j, j])) || A[j, j] == 0
            S[j, :] .= 0
            S[:, j] .= 0
            continue
        end
        kept[j] = true
        col = S[:, j]
        # The zeros of the pivot's column change nothing: with bin dummies or splines that
        # are not joined at the knots the matrix is in blocks, and a sweep touches one block.
        nz = findall(!iszero, col)
        @inbounds for b in nz
            cb = col[b]
            for a in nz
                S[a, b] -= (col[a] * cb) / piv
            end
        end
        S[:, j] .= col ./ piv
        S[j, :] .= col ./ piv
        S[j, j] = -1 / piv
    end
    inv_ = zeros(k, k)
    K = findall(kept)
    isempty(K) || (inv_[K, K] = inv(cholesky(Symmetric(A[K, K]))))
    return inv_, kept
end

# Mata's diag0cnt(): the zeros on the diagonal.
diag0cnt(A::AbstractMatrix) = count(iszero, diag(A))

# A fitted regression: coefficients and variance as Stata leaves them in e(b) and e(V), with
# zeros for omitted columns.
struct RegFit
    b::Vector{Float64}
    V::Matrix{Float64}
end

# The variance estimators of `regress`: :ols, :robust (HC1), :hc2, :hc3 and :cluster.
function vcename(v::Union{Symbol,AbstractString})
    s = lowercase(String(v))
    s in ("robust", "r", "hc1") && return :robust
    s in ("ols", "hc0") && return :ols
    s == "hc2" && return :hc2
    s == "hc3" && return :hc3
    s in ("cluster", "cl", "clu", "clus", "clust", "cluste", "cr1") && return :cluster
    fail("vce = :$v is not one of :robust, :ols, :hc2, :hc3 and :cluster")
end

# Stata codes a cluster column 1, 2, ... in ascending order of its values, missing values 0.
function clustercodes(v::AbstractVector)
    if v isa AbstractVector{Float64} && !isempty(v) && issorted(v) && isfinite(v[1]) && isfinite(v[end])
        # Sorted data with no missing value (the DPI selector's x): the codes count the runs
        # of equal values, the same codes as the general case gives. An infinity is a missing
        # value (`present`), so sorted data are all present when both ends are finite.
        out = Vector{Int}(undef, length(v))
        c = 1
        out[1] = 1
        @inbounds for i in 2:length(v)
            isequal(v[i], v[i-1]) || (c += 1)
            out[i] = c
        end
        return out
    end
    keep = [present(x) for x in v]
    out = zeros(Int, length(v))
    any(keep) || return out
    out[keep] = codes(v, keep)
    return out
end
