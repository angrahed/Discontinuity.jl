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
function macro_number(x::Real)
    x = Float64(x)
    (x == 0 || !isfinite(x)) && return x
    a = abs(x)
    (a < 1e-5 || a >= 1e16) && return parse(Float64, @sprintf("%.11e", x))
    e = floor(Int, log10(a))
    digits = e >= 0 ? 16 : min(16, 17 + e)
    return parse(Float64, @sprintf("%.*e", digits - 1, x))
end

# Stata's missing value where an integer may be missing (a number of bins, a degree).
const MaybeInt = Union{Int,Missing}

# a^b, missing (NaN) where Stata's power of a negative number to a fraction is missing.
stata_pow(a::Real, b::Real) = a < 0 && !isinteger(b) ? NaN : Float64(a)^b

# ceil() as Stata applies it to a missing or non-finite number.
stata_ceil(x::Real) = isfinite(x) ? Int(ceil(x)) : missing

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
    W = ws === nothing ? Float64(length(xs)) : sum(ws)
    return [cumpctile(xs, ws, W * k / nq) for k in 1:nq-1]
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
# `1 + irecode(x, k2, ..., k_{J})`. The knots pass through macros first.
function irecode_bins(x::AbstractVector{Float64}, knots::AbstractVector{Float64})
    inner = macro_number.(knots[2:end-1])
    return [1 + searchsortedfirst(inner, v) - 1 for v in x]
end

# The distinct values in ascending order, as Mata's uniqrows() and `tab, matrow()` give them:
# -0.0 and 0.0 are one value in Stata.
uniqsorted(v::AbstractVector{Float64}) = sort!(unique(v .+ 0.0))

# The number of distinct values of sorted data (binsreg_uniq with one bin).
ndistinct(xs::AbstractVector{Float64}) = isempty(xs) ? 0 : 1 + count(i -> xs[i] != xs[i-1], 2:length(xs))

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
        S .-= (col * col') ./ piv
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

# `regress y X [wt], nocon vce()` (or with a constant, which Stata puts last). Rows whose
# cluster is missing (code 0) are left out, as `regress, vce(cluster)` leaves them out.
# Columns that are collinear with earlier ones are omitted, the constant kept first.
function stata_regress(y::AbstractVector{Float64}, X::AbstractMatrix{Float64}, wt::Weights;
                       vce::Symbol = :ols, cluster::Union{Nothing,AbstractVector{Int}} = nothing,
                       constant::Bool = false)
    if vce === :cluster && cluster !== nothing && any(==(0), cluster)
        rows = findall(!=(0), cluster)
        return stata_regress(y[rows], X[rows, :], wt[rows]; vce, cluster = cluster[rows], constant)
    end
    n = length(y)
    Z = constant ? hcat(X, ones(n)) : Matrix{Float64}(X)
    k = size(Z, 2)
    w = hasweights(wt) ? wt.w : ones(n)
    ZW = Z .* w
    A = Z' * ZW
    order = constant ? [k; 1:k-1] : collect(1:k)
    Ainv, kept = invsym(A; order)
    b = zeros(k)
    K = findall(kept)
    isempty(K) || (b[K] = cholesky(Symmetric(A[K, K])) \ (ZW[:, K]' * y))
    e = y .- Z * b
    rank = count(kept)
    N = wt.kind === :fweight ? sum(w) : Float64(n)
    if vce === :ols
        s2 = sum(w .* e .^ 2) / (N - rank)
        V = s2 .* Ainv
    elseif vce === :robust
        meat = wt.kind === :fweight ? Z' * (Z .* (w .* e .^ 2)) : Z' * (Z .* ((w .* e) .^ 2))
        V = (N / (N - rank)) .* (Ainv * meat * Ainv)
    elseif vce === :hc2 || vce === :hc3
        # Leverage of one observation; a frequency weight counts copies of it.
        h = vec(sum((Z * Ainv) .* Z; dims = 2))
        u2 = wt.kind === :fweight ? w .* e .^ 2 : (h .*= w; (w .* e) .^ 2)
        u2 ./= vce === :hc2 ? (1 .- h) : (1 .- h) .^ 2
        V = Ainv * (Z' * (Z .* u2)) * Ainv
    elseif vce === :cluster
        cluster === nothing && fail("vce = :cluster needs a cluster column")
        S = zeros(maximum(cluster), k)
        we = w .* e
        for i in 1:n
            @inbounds for j in 1:k
                S[cluster[i], j] += we[i] * Z[i, j]
            end
        end
        S = S[sort!(unique(cluster)), :]
        G = size(S, 1)
        V = ((N - 1) / (N - rank) * G / (G - 1)) .* (Ainv * (S' * S) * Ainv)
    else
        fail("vce = :$vce is not supported")
    end
    V = (V .+ V') ./ 2
    return RegFit(b, V)
end

# Stata codes a cluster column 1, 2, ... in ascending order of its values, missing values 0.
function clustercodes(v::AbstractVector)
    keep = [present(x) for x in v]
    out = zeros(Int, length(v))
    any(keep) || return out
    out[keep] = codes(v, keep)
    return out
end
