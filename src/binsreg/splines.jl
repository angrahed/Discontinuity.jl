# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Mata functions in
# binsreg_functions.do, binsregselect.ado and binspwc.ado. GNU General Public License,
# version 3.
#
# The spline bases, evaluation grids, bias terms and simulated suprema that every command of
# the package builds on.

# A B-spline basis of degree p with s smoothness constraints at the inner knots (s = 0: a
# separate polynomial in each bin), as binsreg_spdes builds it: (p - s + 1)(J - 1) + p + 1
# columns for J bins. A point in bin j has p + 1 B-splines that are not zero there, in the
# columns from (j - 1)(p - s + 1) + 1 on, so a regression on the basis never needs the n-by-k
# matrix: each row contributes its p + 1 values.
struct Spline
    knot::Vector{Float64}
    p::Int
    s::Int
    exknot::Vector{Float64}       # the knots extended: the ends p + 1 times, the inner p - s + 1 times
end

function Spline(knot::AbstractVector{Float64}, p::Int, s::Int)
    k = length(knot)
    width = p - s + 1
    exknot = k > 2 ?
        vcat(fill(knot[1], p + 1), repeat(knot[2:k-1]; inner = width), fill(knot[k], p + 1)) :
        vcat(fill(knot[1], p + 1), fill(knot[k], p + 1))
    return Spline(collect(Float64, knot), p, s, exknot)
end

# Dummies for bins 1, ..., nbins (`ibn.xcat`): degree 0, whose knots are never read.
dummyspline(nbins::Int) = Spline(collect(Float64, 0:nbins), 0, 0)

ncols(S::Spline) = nseries(S.p, S.s, length(S.knot) - 1)

# The p + 1 B-splines, or their deriv-th derivatives, that are not zero at x in bin j, written
# to v[1:p+1]; returns the column of the first. The arithmetic is binsreg_spdes's, step for step.
function spline!(v::AbstractVector{Float64}, S::Spline, x::Float64, j::Int, deriv::Int)
    p, knot, ex = S.p, S.knot, S.exknot
    width = p - S.s + 1
    c = (j - 1) * width + 1
    if p == 0                                   # bin dummies
        v[1] = 1.0
        return c
    end
    if p == 1 && S.s <= 1 && deriv <= 1         # Mata's shortcut for linear splines
        if deriv == 0
            w = (x - knot[j]) / (knot[j+1] - knot[j])
            v[1], v[2] = 1 - w, w
        else
            w = 1 / (knot[j+1] - knot[j])
            v[1], v[2] = -w, w
        end
        return c
    end
    if p < deriv
        v[1:p+1] .= 0.0
        return c
    end
    ind = (p + 1) + (j - 1) * width             # lk[m] = ex[ind - p + m], rk[m] = ex[ind + m]
    @inbounds begin
        v[1] = 1.0
        for i in 1:p-deriv                      # the recursion up to degree p - deriv
            v[i+1] = 0.0 + (x - ex[ind-i+i]) / (ex[ind+i] - ex[ind-i+i]) * v[i]
            for m in i:-1:2
                tl = ex[ind-i+m]
                w = (x - tl) / (ex[ind+m] - tl)
                tl1 = ex[ind-i+m-1]
                w1 = (x - tl1) / (ex[ind+m-1] - tl1)
                v[m] = (1 - w) * v[m] + w1 * v[m-1]
            end
            tl = ex[ind-i+1]
            w = (x - tl) / (ex[ind+1] - tl)
            v[1] = (1 - w) * v[1] + 0.0
        end
        for i in p-deriv+1:p                    # then the derivatives
            v[i+1] = (1 / (ex[ind+i] - ex[ind-i+i]) * v[i] - 0.0) * i
            for m in i:-1:2
                w = 1 / (ex[ind+m] - ex[ind-i+m])
                w1 = 1 / (ex[ind+m-1] - ex[ind-i+m-1])
                v[m] = (w1 * v[m-1] - w * v[m]) * i
            end
            v[1] = (0.0 - 1 / (ex[ind+1] - ex[ind-i+1]) * v[1]) * i
        end
    end
    return c
end

# binsreg_spdes: the basis, or its deriv-th derivative, at the points x in bins xcat, as a
# matrix. Used at evaluation grids, which are short; fits on the sample use LocalDesign.
function spdes(x::AbstractVector{Float64}, knot::AbstractVector{Float64},
               xcat::AbstractVector{<:Integer}, degree::Int, deriv::Int, s::Int)
    S = Spline(knot, degree, s)
    vm = zeros(length(x), ncols(S))
    v = zeros(degree + 1)
    for r in eachindex(x)
        c = spline!(v, S, x[r], xcat[r], deriv)
        vm[r, c:c+degree] = v
    end
    return vm
end

# The number of columns of that basis.
nseries(p::Int, s::Int, nbins::Int) = (p - s + 1) * (nbins - 1) + p + 1

# binsreg_grids: n evenly spaced points inside each bin plus the inner knots, as the vectors
# (point, whether it is an inner knot, bin). The points are running sums of the step, as in
# Mata, so they carry the same rounding.
function grids(knot::AbstractVector{Float64}, n::Int)
    r = length(knot)
    isknot = repeat([true; falses(n)], r - 1)[2:end]
    bin = repeat(1:r-1; inner = n + 1)[1:end-1]
    h = (knot[2:r] .- knot[1:r-1]) ./ (n + 1)
    grid = cumsum(vcat(knot[1], repeat(h; inner = n + 1)))[2:end-1]
    return grid, isknot, collect(bin)
end

# binsreg_pred: fitted values X b and standard errors sqrt(diag(X V X')).
predxb(X::AbstractMatrix{Float64}, b::AbstractVector{Float64}) = X * b
predse(X::AbstractMatrix{Float64}, V::AbstractMatrix{Float64}) = sqrt.(max.(vec(sum((X * V) .* X; dims = 2)), 0.0))

# bernpoly: the Bernoulli polynomial of the given degree.
function bernpoly(x::AbstractVector{Float64}, degree::Int)
    degree == 0 && return ones(length(x))
    degree == 1 && return x .- 0.5
    degree == 2 && return x .^ 2 .- x .+ 1 / 6
    degree == 3 && return x .^ 3 .- 1.5 .* x .^ 2 .+ 0.5 .* x
    degree == 4 && return x .^ 4 .- 2 .* x .^ 3 .+ x .^ 2 .- 1 / 30
    degree == 5 && return x .^ 5 .- 2.5 .* x .^ 4 .+ 5 / 3 .* x .^ 3 .- 1 / 6 .* x
    degree == 6 && return x .^ 6 .- 3 .* x .^ 5 .+ 2.5 .* x .^ 4 .- 0.5 .* x .^ 2 .+ 1 / 42
    fail("p is too large: the bias of splines of degree above 5 is not available")
end

# binsregselect_bias_vec: the leading term of a spline's approximation error at each point.
function bias_vec(x::AbstractVector{Float64}, xcat::AbstractVector{<:Integer},
                  knot::AbstractVector{Float64}, degree::Int, deriv::Int)
    widths = knot[2:end] .- knot[1:end-1]
    h = widths[xcat]
    tl = knot[1:end-1][xcat]
    m = degree + 1 - deriv
    return bernpoly((x .- tl) ./ h, m) ./ factorial(m) .* h .^ m
end

# binsregselect_binmean: each point's bin mean of y, for points sorted by bin.
function binmean(y::AbstractVector{Float64}, xcat::AbstractVector{<:Integer}, nbins::Int)
    out = similar(y)
    for rows in binranges(xcat, nbins)
        isempty(rows) || (out[rows] .= sum(view(y, rows)) / length(rows))
    end
    return out
end

# The rows of each bin, for rows sorted by bin (as x sorts them): bin j is rows[j].
function binranges(xcat::AbstractVector{<:Integer}, nbins::Int)
    out = Vector{UnitRange{Int}}(undef, nbins)
    i = 1
    n = length(xcat)
    for j in 1:nbins
        start = i
        while i <= n && xcat[i] == j
            i += 1
        end
        out[j] = start:i-1
    end
    i == n + 1 || fail("internal: the rows are not sorted by bin")
    return out
end

# ----------------------------------------------------------------------------------------
# Simulation

# A square root of a variance matrix as binsreg_pval takes it: the Cholesky factor when the
# matrix has full rank, else U diag(sqrt(sv)) U' from its singular value decomposition.
function sqrtcov(V::AbstractMatrix{Float64})
    F = cholesky(Symmetric(V); check = false)
    issuccess(F) && return Matrix(F.L)
    S = svd(V)
    return S.U * Diagonal(sqrt.(max.(S.S, 0.0))) * S.U'
end

# Draws of t = X L z / se for z standard normal, with L L' = V, nsims of them, in chunks as
# Mata draws them (chunks set by the rows of the whole grid). `f` reduces each chunk's draws
# (one column per draw) to what the caller needs. It sees only the points with sampling error
# (`drawnpoints`), and is not called when there are none; the draws are taken all the same, as
# Mata takes them, so the next simulation (another group's band, another test) starts where it
# would have. Returns whether any point was drawn at.
function simulate(f, rng::AbstractRNG, X::AbstractMatrix{Float64}, se::AbstractVector{Float64},
                  V::AbstractMatrix{Float64}, nsims::Int)
    k = size(X, 2)
    chunk = clamp(fld(5_000_000, max(1, size(X, 1))), 1, max(nsims, 1))
    X, se = drawnpoints(X, se)
    any_ = !isempty(se)
    num = any_ ? X * sqrtcov(V) : X
    i = 1
    while i <= nsims
        reps = min(chunk, nsims - i + 1)
        z = randn(rng, k, reps)
        any_ && f((num * z) ./ se, i:i+reps-1)
        i += reps
    end
    return any_
end

# binsreg_pval's quantile of simulated statistics: the order statistic at alpha nsims, or the
# mean of two when alpha nsims is whole.
function mataquantile(t::AbstractVector{Float64}, alpha::Float64)
    rep = length(t)
    s = sort(t)
    w = alpha * rep
    j = floor(Int, w)
    w = w - j > 0 ? 1.0 : 0.5
    j1 = min(j + 1, rep)
    j = max(j, 1)
    return (1 - w) * s[j] + w * s[j1]
end

# The Lp norm Mata takes of each column of t: the mean of |t|^lp to the 1/lp, or the largest
# |t| for lp = Inf.
colnorm(t::AbstractMatrix{Float64}, lp::Float64) =
    isinf(lp) ? vec(maximum(abs, t; dims = 1)) : vec(sum(abs.(t) .^ lp; dims = 1) ./ size(t, 1)) .^ (1 / lp)

# The points of a grid that a simulation draws at. A point whose standard error is zero has no
# sampling error: only columns with no variance reach it, as where binsglm fits a bin by its
# limit (glmdegenerate) or a least-squares bin's residuals are all zero. Mata has no infinity,
# so its t there, x/0, is a missing value in every draw, and colmax(), colmin() and mean() pass
# over it (mean() drops each row that holds a missing value; Stata 19 checked on 3 December
# 2026). So do the statistics (`shapestat`, which skips t that are not finite) and the draws
# (`simulate`, which leaves such points out). Nothing else changes, the draws included: they are
# the draws on the grid without such points, and those of the frozen port.
drawn(s::Float64) = s > 0 && isfinite(s)
function drawnpoints(X::AbstractMatrix{Float64}, se::AbstractVector{Float64})
    all(drawn, se) && return X, se
    keep = findall(drawn, se)
    return X[keep, :], se[keep]
end

# binsreg_pval with a critical value only: the level quantile of sup |t| over the grid, over the
# points with sampling error (NaN when there are none).
function critical_value(rng::AbstractRNG, X::AbstractMatrix{Float64}, se::AbstractVector{Float64},
                        V::AbstractMatrix{Float64}, nsims::Int, level::Float64)
    tabs = Vector{Float64}(undef, nsims)
    drew = simulate(rng, X, se, V, nsims) do t, idx
        tabs[idx] = vec(maximum(abs, t; dims = 1))
    end
    return drew ? mataquantile(tabs, level) : NaN
end

# binsreg_pval with p-values only: for each test (statistic, side), the share of draws at
# least as extreme, side 1 the largest t, 2 the smallest, 3 the Lp norm of t, over the points
# with sampling error. A test without a statistic (NaN: no point of its own had a finite t), or
# a grid without such points, has a NaN p-value; Mata compares with its missing value there and
# reports 0 or 1.
function simulated_pvalues(rng::AbstractRNG, X::AbstractMatrix{Float64}, se::AbstractVector{Float64},
                           V::AbstractMatrix{Float64}, nsims::Int, stats::AbstractVector{Float64},
                           sides::AbstractVector{Int}, lp::Float64)
    count_ = zeros(length(stats))
    drew = simulate(rng, X, se, V, nsims) do t, _
        tmax = any(==(1), sides) ? vec(maximum(t; dims = 1)) : nothing
        tmin = any(==(2), sides) ? vec(minimum(t; dims = 1)) : nothing
        tabs = any(==(3), sides) ? colnorm(t, lp) : nothing
        for (j, (st, side)) in enumerate(zip(stats, sides))
            count_[j] += side == 1 ? count(>=(st), tmax) : side == 2 ? count(<=(st), tmin) : count(>=(st), tabs)
        end
    end
    return [!drew || isnan(st) ? NaN : c / nsims for (st, c) in zip(stats, count_)]
end
