# The local-polynomial density estimator on each side of the cutoff (rddensity_fv() in
# rddensity 3.0, a Stata package by Matias D. Cattaneo, Michael Jansson and Xinwei Ma, free
# software under the GNU General Public License, version 3, as is this code).
#
# The empirical distribution function Y, at position i of the sorted sample (i - 1)/(N - 1), or
# with mass points the value at the last position of i's run, is regressed on a polynomial in
# the running variable within the bandwidths, weighted by the kernel. The slope at the cutoff is
# the density. Unrestricted, each side has its own polynomial; restricted, the two sides share
# every coefficient but the slope. Both are summed over the window's runs of equal values in one
# pass, in a basis that keeps the Gram matrix well conditioned (basis.jl). The jackknife
# variance is a second pass, from the far right end of the window to the far left: each row's
# leave-one-out influence is the sum of the scores of the rows to its right.
#
# A fit needs as many distinct values with a positive kernel weight as it has coefficients.
# Where it has fewer, or the values it has do not determine the coefficients, the fit has no
# solution: Stata's invsym() then returns a generalised inverse and numbers without meaning (a
# density of zero, a test statistic of 20), and here the test fails with an error, while the
# pilot fits of the bandwidth selection report the side as not estimated.

# The estimates of one fit: the densities on the left and the right, their difference and their
# sum (right less left, right plus left); the variance of each; and the coefficient of the s-th
# power of the running variable in the same four forms (the bias term of rdbwdensity). A side
# whose fit has no solution is NaN, and so are the difference and the sum.
struct DensityEstimate
    f::NTuple{4,Float64}
    v::NTuple{4,Float64}
    b::NTuple{4,Float64}
end

fourways(l, r) = (l, r, r - l, r + l)

# The fit of order `order` within (hl, hr), positions lo..hi of the sample. `s` is the power
# whose coefficient is wanted (none when s < 2); `vce` is :jackknife, :plugin or :none. With
# `strict`, a fit without a solution is an error; without, its estimates are NaN.
function density_fit(S::DensitySample, lo::Int, hi::Int, hl::Float64, hr::Float64, order::Int, s::Int,
                     kernel::Symbol, restricted::Bool, vce::Symbol, mass::Bool, strict::Bool)
    order + 1 + restricted <= MAXTERMS ||
        fail("a local polynomial of order $order is above the highest supported, $(MAXTERMS - 1 - restricted)")
    kern = rdkernel(kernel)
    return restricted ? restricted_fit(S, lo, hi, hl, order, s, kern, kernel, vce, mass, strict) :
           unrestricted_fit(S, lo, hi, hl, hr, order, s, kern, kernel, vce, mass, strict)
end

# Y summed over the run of positions i..j.
@inline ysum(i::Int, j::Int, N::Int, mass::Bool) =
    mass ? (j - i + 1) * ((j - 1) / (N - 1)) : div((j - i + 1) * (i + j - 2), 2) / (N - 1)

const NOSCORE = (0.0, 0.0)

# ----------------------------------------------------------------------------------------
# Unrestricted: each side on its own, in the distance t = |X| / h

# One side's fit: the slope with respect to X, the coefficient of X^s, the slope's functional
# on the scores (for the jackknife) and the basis.
struct SideFit
    slope::Float64
    power::Float64
    g::Vector{Float64}
    B::Basis
    K::Int
end

# The rows of one side, positions a..b, fed to an accumulator. Returns the number of distinct
# values with a positive kernel weight.
function side_rows!(acc, S::DensitySample, a::Int, b::Int, h::Float64, sgn::Float64, B::Basis, K::Int,
                    kern::RDKernel, mass::Bool)
    φ = zeros(K)
    X, N = S.X, S.N
    distinct = 0
    i = a
    @inbounds while i <= b
        j = runend(X, i, b)
        t = sgn * X[i] / h
        w = kernelweight(kern, t)
        distinct += w > 0
        basis!(φ, B, t, K)
        add!(acc, φ, K, w * (j - i + 1), (w * ysum(i, j, N, mass),))
        i = j + 1
    end
    return distinct
end

# One side's fit over positions a..b, where t = sgn X / h; `nothing` when the rows do not
# determine it. The basis spans the distances from the cutoff to the farthest row.
function side_fit(S::DensitySample, a::Int, b::Int, h::Float64, sgn::Float64, order::Int, s::Int,
                  kern::RDKernel, mass::Bool)
    K = order + 1
    a <= b || return nothing
    B = Basis(onesided(kern), 0.0, sgn * S.X[sgn < 0 ? a : b] / h)
    sums = GramSums(K, 1)
    side_rows!(sums, S, a, b, h, sgn, B, K, kern, mass) >= K || return nothing
    sol = solution(sums)
    if sol === nothing
        rows = Rotations(K, 1)
        side_rows!(rows, S, a, b, h, sgn, B, K, kern, mass)
        sol = solution(rows, sums)
        sol === nothing && return nothing
    end
    coef = view(sol.coef, :, 1)
    first = taylor(B, K, 1)
    slope = sgn * dot(first, coef) / h
    pw = s >= 2 ? sgn^s * dot(taylor(B, K, s), coef) / h^s : NaN
    return SideFit(slope, pw, functional(sol, first) .* (sgn / h), B, K)
end

# The distinct values with a positive kernel weight among positions a..b, for the message of
# a fit that has no solution.
function weighted_values(X::Vector{Float64}, a::Int, b::Int, h::Float64, kern::RDKernel)
    distinct = 0
    i = a
    while i <= b
        j = runend(X, i, b)
        distinct += kernelweight(kern, abs(X[i]) / h) > 0
        i = j + 1
    end
    return distinct
end

function side_error(S::DensitySample, a::Int, b::Int, h::Float64, order::Int, kern::RDKernel, side::String)
    n = weighted_values(S.X, a, b, h, kern)
    n < order + 1 && fail("Not enough distinct values on the $side to perform calculations: a fit of order $order " *
                          "needs $(order + 1) with a positive kernel weight within the bandwidth, and there " *
                          (n == 1 ? "is 1." : "are $n."))
    fail("The observations on the $side within the bandwidth do not determine a fit of order $order.")
end

# The scores of the run ending at position j: the slope functional of its side on its row. A
# side without a fit has none.
struct SideScores
    X::Vector{Float64}
    nneg::Int
    hl::Float64
    hr::Float64
    left::Union{Nothing,SideFit}
    right::Union{Nothing,SideFit}
    φ::Vector{Float64}
end

@inline function sidescore(fit::SideFit, φ::Vector{Float64}, t::Float64, kern::RDKernel)
    basis!(φ, fit.B, t, fit.K)
    z = 0.0
    @inbounds for k in 1:fit.K
        z += φ[k] * fit.g[k]
    end
    return kernelweight(kern, t) * z
end

@inline function scores(sc::SideScores, kern::RDKernel, j::Int)
    if j <= sc.nneg
        sc.left === nothing && return NOSCORE
        return (sidescore(sc.left, sc.φ, -sc.X[j] / sc.hl, kern), 0.0)
    end
    sc.right === nothing && return NOSCORE
    return (0.0, sidescore(sc.right, sc.φ, sc.X[j] / sc.hr, kern))
end

function unrestricted_fit(S::DensitySample, lo::Int, hi::Int, hl::Float64, hr::Float64, order::Int, s::Int,
                          kern::RDKernel, kernel::Symbol, vce::Symbol, mass::Bool, strict::Bool)
    l = side_fit(S, lo, S.nneg, hl, -1.0, order, s, kern, mass)
    r = side_fit(S, S.nneg + 1, hi, hr, 1.0, order, s, kern, mass)
    if strict
        l === nothing && side_error(S, lo, S.nneg, hl, order, kern, "left")
        r === nothing && side_error(S, S.nneg + 1, hi, hr, order, kern, "right")
    end
    fl = l === nothing ? NaN : l.slope
    fr = r === nothing ? NaN : r.slope
    bias = s < 2 ? ntuple(_ -> NaN, 4) : fourways(l === nothing ? NaN : l.power, r === nothing ? NaN : r.power)
    if vce === :jackknife
        K = order + 1
        V11, V22, V12 = jackknife(S, lo, hi, mass, SideScores(S.X, S.nneg, hl, hr, l, r, zeros(K)), kern)
        l === nothing && (V11 = V12 = NaN)
        r === nothing && (V22 = V12 = NaN)
    elseif vce === :plugin
        varv = VARV0[kernel][order]
        V11, V22, V12 = fl * varv / (S.N * hl), fr * varv / (S.N * hr), 0.0
    else
        V11 = V22 = V12 = NaN
    end
    return DensityEstimate(fourways(fl, fr), (V11, V22, V11 + V22 - 2 * V12, V11 + V22 + 2 * V12), bias)
end

# ----------------------------------------------------------------------------------------
# Restricted: both sides share one polynomial in r = X / h and differ in the slope, which adds
# to the basis a ramp on one side of the cutoff, max(-r, 0) or max(r, 0) (Stata's two columns
# of r below and above the cutoff span the same space with r itself). The ramp goes on the side
# whose rows reach less far: on the other it would be all but r itself when one side is short.

struct KinkedBasis
    poly::Basis
    side::Int                    # -1: the ramp is below the cutoff; 1: above
    reach::Float64               # the ramp is one at the side's farthest row
end

@inline function basis!(φ::Vector{Float64}, B::KinkedBasis, r::Float64, K::Int)
    basis!(φ, B.poly, r, K - 1)
    @inbounds φ[K] = max(B.side * r, 0.0) / B.reach
    return φ
end

struct KinkedFit
    slope_l::Float64
    slope_r::Float64
    power::Float64
    gl::Vector{Float64}
    gr::Vector{Float64}
    B::KinkedBasis
    K::Int
end

# The rows of positions lo..hi fed to an accumulator. Returns the numbers of distinct values
# with a positive kernel weight below the cutoff, above it, and at it.
function kinked_rows!(acc, S::DensitySample, lo::Int, hi::Int, h::Float64, B::KinkedBasis, K::Int,
                      kern::RDKernel, mass::Bool)
    φ = zeros(K)
    X, N = S.X, S.N
    below = above = at = 0
    i = lo
    @inbounds while i <= hi
        j = runend(X, i, hi)
        r = X[i] / h
        w = kernelweight(kern, abs(r))
        if w > 0
            r < 0 ? (below += 1) : r > 0 ? (above += 1) : (at += 1)
        end
        basis!(φ, B, r, K)
        add!(acc, φ, K, w * (j - i + 1), (w * ysum(i, j, N, mass),))
        i = j + 1
    end
    return below, above, at
end

# The restricted fit over positions lo..hi; `nothing` when the rows do not determine it. Each
# side needs a value away from the cutoff, for its slope.
function kinked_fit(S::DensitySample, lo::Int, hi::Int, h::Float64, order::Int, s::Int, kern::RDKernel, mass::Bool)
    K = order + 2
    lo <= hi || return nothing
    rlo, rhi = min(S.X[lo] / h, 0.0), max(S.X[hi] / h, 0.0)
    (rlo < 0 && rhi > 0) || return nothing
    side = -rlo <= rhi ? -1 : 1
    B = KinkedBasis(Basis(twosided(kern), rlo, rhi), side, side < 0 ? -rlo : rhi)
    sums = GramSums(K, 1)
    below, above, at = kinked_rows!(sums, S, lo, hi, h, B, K, kern, mass)
    (below >= 1 && above >= 1 && below + above + at >= K) || return nothing
    sol = solution(sums)
    if sol === nothing
        rows = Rotations(K, 1)
        kinked_rows!(rows, S, lo, hi, h, B, K, kern, mass)
        sol = solution(rows, sums)
        sol === nothing && return nothing
    end
    coef = view(sol.coef, :, 1)
    # The slope of the polynomial at the cutoff, and that of the ramp on its side.
    al = [taylor(B.poly, K - 1, 1); side < 0 ? -1 / B.reach : 0.0]
    ar = [taylor(B.poly, K - 1, 1); side > 0 ? 1 / B.reach : 0.0]
    pw = s >= 2 ? dot(taylor(B.poly, K - 1, s), view(coef, 1:K-1)) / h^s : NaN
    return KinkedFit(dot(al, coef) / h, dot(ar, coef) / h, pw, functional(sol, al) ./ h, functional(sol, ar) ./ h, B, K)
end

function kinked_error(S::DensitySample, lo::Int, hi::Int, h::Float64, order::Int, kern::RDKernel)
    below = weighted_values(S.X, lo, S.nneg, h, kern)
    above = weighted_values(S.X, S.nneg + 1, hi, h, kern)
    at = S.nneg < hi && S.X[S.nneg+1] == 0
    below == 0 && fail("Not enough distinct values on the left to perform calculations: none has a positive " *
                       "kernel weight within the bandwidth.")
    above - at == 0 && fail("Not enough distinct values on the right to perform calculations: none away from " *
                            "the cutoff has a positive kernel weight within the bandwidth.")
    below + above < order + 2 &&
        fail("Not enough distinct values to perform calculations: the restricted fit of order $order needs " *
             "$(order + 2) with a positive kernel weight within the bandwidth, and there are $(below + above).")
    fail("The observations within the bandwidth do not determine the restricted fit of order $order.")
end

struct KinkedScores
    X::Vector{Float64}
    h::Float64
    fit::Union{Nothing,KinkedFit}
    φ::Vector{Float64}
end

@inline function scores(sc::KinkedScores, kern::RDKernel, j::Int)
    fit = sc.fit
    fit === nothing && return NOSCORE
    r = sc.X[j] / sc.h
    w = kernelweight(kern, abs(r))
    φ = basis!(sc.φ, fit.B, r, fit.K)
    zl = zr = 0.0
    @inbounds for k in 1:fit.K
        zl += φ[k] * fit.gl[k]
        zr += φ[k] * fit.gr[k]
    end
    return (w * zl, w * zr)
end

function restricted_fit(S::DensitySample, lo::Int, hi::Int, h::Float64, order::Int, s::Int, kern::RDKernel,
                        kernel::Symbol, vce::Symbol, mass::Bool, strict::Bool)
    F = kinked_fit(S, lo, hi, h, order, s, kern, mass)
    strict && F === nothing && kinked_error(S, lo, hi, h, order, kern)
    fl, fr, pw = F === nothing ? (NaN, NaN, NaN) : (F.slope_l, F.slope_r, F.power)
    bias = s < 2 ? ntuple(_ -> NaN, 4) : (pw, pw, isnan(pw) ? NaN : 0.0, 2 * pw)
    if F === nothing
        V11 = V22 = V12 = NaN
    elseif vce === :jackknife
        V11, V22, V12 = jackknife(S, lo, hi, mass, KinkedScores(S.X, h, F, zeros(F.K)), kern)
    elseif vce === :plugin
        V = plugin_restricted(fl, fr, order, kernel, S.N, h)
        V11, V22, V12 = V[1, 1], V[2, 2], V[1, 2]
    else
        V11 = V22 = V12 = NaN
    end
    return DensityEstimate(fourways(fl, fr), (V11, V22, V11 + V22 - 2 * V12, V11 + V22 + 2 * V12), bias)
end

# ----------------------------------------------------------------------------------------
# The jackknife

# The variance of the two slopes: each row's influence M is the sum of the scores z of the rows
# to its right (in the sorted sample), divided by N - 1, and V = sum(M M'). With mass points a
# run of f equal values counts as one row of weight f whose influence adds the scores of the
# run's other f - 1 rows. `scores(sc, kern, j)` gives the two scores of the run ending at
# position j.
function jackknife(S::DensitySample, lo::Int, hi::Int, mass::Bool, sc, kern::RDKernel)
    X = S.X
    S1 = S2 = 0.0
    V11 = V22 = V12 = 0.0
    j = hi
    @inbounds while j >= lo
        i = runstart(X, j, lo)
        f = j - i + 1
        z1, z2 = scores(sc, kern, j)
        if mass
            M1 = S1 + (f - 1) * z1
            M2 = S2 + (f - 1) * z2
            V11 += f * M1 * M1
            V22 += f * M2 * M2
            V12 += f * M1 * M2
        else
            # The run's rows, from the right: M = S + m z for m = 0, ..., f - 1.
            a = f * (f - 1) / 2
            b = (f - 1) * f * (2f - 1) / 6
            V11 += f * S1 * S1 + 2a * S1 * z1 + b * z1 * z1
            V22 += f * S2 * S2 + 2a * S2 * z2 + b * z2 * z2
            V12 += f * S1 * S2 + a * (S1 * z2 + S2 * z1) + b * z1 * z2
        end
        S1 += f * z1
        S2 += f * z2
        j = i - 1
    end
    d = Float64(S.N - 1)^2
    return V11 / d, V22 / d, V12 / d
end

# vce(plugin) in the restricted model: the asymptotic variance from the kernel constants, with
# the two densities in place of the unknown ones.
function plugin_restricted(fl::Real, fr::Real, p::Int, kernel::Symbol, N::Int, hl::Real)
    k = 1:p+2
    Psi = PSI[k, k]
    Splus = SPLUS[kernel][k, k]
    Gplus = GPLUS[kernel][k, k]
    S = mata_invsym(fr * Splus + fl * (Psi * Splus * Psi))
    return S[1:2, :] * (fr^3 * Gplus + fl^3 * (Psi * Gplus * Psi)) * S[:, 1:2] / (N * hl)
end
