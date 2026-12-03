# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Mata functions in
# binsreg_functions.do, binsregselect.ado and binspwc.ado. GNU General Public License,
# version 3.
#
# The spline bases, evaluation grids, bias terms and simulated suprema that every command of
# the package builds on.

# binsreg_spdes: the B-spline basis of degree `degree` with `s` smoothness constraints at the
# inner knots (s = 0: a separate polynomial in each bin), or its deriv-th derivative, at the
# points x, whose bins are xcat. The basis has (degree - s + 1)(J - 1) + degree + 1 columns for
# J bins.
function spdes(x::AbstractVector{Float64}, knot::AbstractVector{Float64},
               xcat::AbstractVector{<:Integer}, degree::Int, deriv::Int, s::Int)
    k = length(knot)
    n = length(x)
    width = degree - s + 1                      # degree - sm in Mata, sm = s - 1
    if degree == 0 && s == 0                    # bin dummies
        vm = zeros(n, k - 1)
        for r in 1:n
            vm[r, xcat[r]] = 1.0
        end
        return vm
    end
    if degree == 1 && s <= 1 && deriv <= 1      # Mata's shortcut for linear splines
        vm = zeros(n, (k - 2) * width + 2)
        for r in 1:n
            i = xcat[r]
            c = (i - 1) * width + 1
            if deriv == 0
                w = (x[r] - knot[i]) / (knot[i+1] - knot[i])
                vm[r, c] = 1 - w
                vm[r, c+1] = w
            else
                w = 1 / (knot[i+1] - knot[i])
                vm[r, c] = -w
                vm[r, c+1] = w
            end
        end
        return vm
    end

    # Extended knots, and the knots left and right of each point's bin.
    exknot = k > 2 ?
        vcat(fill(knot[1], degree + 1), repeat(knot[2:k-1]; inner = width), fill(knot[k], degree + 1)) :
        vcat(fill(knot[1], degree + 1), fill(knot[k], degree + 1))
    lk = Matrix{Float64}(undef, n, degree)
    rk = Matrix{Float64}(undef, n, degree)
    for r in 1:n
        ind = (degree + 1) + (xcat[r] - 1) * width
        for i in 1:degree
            lk[r, degree-i+1] = exknot[ind-i+1]
            rk[r, i] = exknot[ind+i]
        end
    end

    # The recursion for the degree + 1 non-zero B-splines at each point.
    bs = ones(n, 1)
    zero_ = zeros(n)
    function derivstep(bs, i)
        w = 1 ./ (rk[:, 1:i] .- lk[:, degree-i+1:degree])
        return (hcat(zero_, w .* bs) .- hcat(w .* bs, zero_)) .* i
    end
    if degree >= 1
        if degree < deriv
            bs = zeros(n, degree + 1)
        else
            for i in 1:degree-deriv
                tl = lk[:, degree-i+1:degree]
                w = (x .- tl) ./ (rk[:, 1:i] .- tl)
                bs = hcat((1 .- w) .* bs, zero_) .+ hcat(zero_, w .* bs)
            end
            for i in degree-deriv+1:degree
                bs = derivstep(bs, i)
            end
        end
    end

    vm = zeros(n, (k - 2) * width + degree + 1)
    for r in 1:n
        c = (xcat[r] - 1) * width + 1
        for j in 1:degree+1
            vm[r, c+j-1] = bs[r, j]
        end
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

# binsregselect_binmean: each point's bin mean of y.
function binmean(y::AbstractVector{Float64}, xcat::AbstractVector{<:Integer}, nbins::Int)
    out = similar(y)
    for j in 1:nbins
        rows = findall(==(j), xcat)
        isempty(rows) || (out[rows] .= sum(y[rows]) / length(rows))
    end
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

# Draws of t = X L z / se for z standard normal, nsims of them, in chunks of rows as Mata
# draws them. `f` reduces each chunk's draws (one column per draw) to what the caller needs.
function simulate(f, rng::AbstractRNG, num::AbstractMatrix{Float64}, se::AbstractVector{Float64},
                  nsims::Int)
    k = size(num, 2)
    chunk = clamp(fld(5_000_000, max(1, size(num, 1))), 1, max(nsims, 1))
    i = 1
    while i <= nsims
        reps = min(chunk, nsims - i + 1)
        f((num * randn(rng, k, reps)) ./ se, i:i+reps-1)
        i += reps
    end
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

# binsreg_pval with a critical value only: the level quantile of sup |t| over the grid.
function critical_value(rng::AbstractRNG, X::AbstractMatrix{Float64}, se::AbstractVector{Float64},
                        V::AbstractMatrix{Float64}, nsims::Int, level::Float64)
    tabs = Vector{Float64}(undef, nsims)
    simulate(rng, X * sqrtcov(V), se, nsims) do t, idx
        tabs[idx] = vec(maximum(abs, t; dims = 1))
    end
    return mataquantile(tabs, level)
end

# binsreg_pval with p-values only: for each test (statistic, side), the share of draws at
# least as extreme, side 1 the largest t, 2 the smallest, 3 the Lp norm of t.
function simulated_pvalues(rng::AbstractRNG, X::AbstractMatrix{Float64}, se::AbstractVector{Float64},
                           V::AbstractMatrix{Float64}, nsims::Int, stats::AbstractVector{Float64},
                           sides::AbstractVector{Int}, lp::Float64)
    count_ = zeros(length(stats))
    simulate(rng, X * sqrtcov(V), se, nsims) do t, _
        tmax = any(==(1), sides) ? vec(maximum(t; dims = 1)) : nothing
        tmin = any(==(2), sides) ? vec(minimum(t; dims = 1)) : nothing
        tabs = any(==(3), sides) ? colnorm(t, lp) : nothing
        for (j, (st, side)) in enumerate(zip(stats, sides))
            count_[j] += side == 1 ? count(>=(st), tmax) : side == 2 ? count(<=(st), tmin) : count(>=(st), tabs)
        end
    end
    return count_ ./ nsims
end
