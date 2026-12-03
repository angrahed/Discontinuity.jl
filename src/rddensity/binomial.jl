# The binomial tests near the cutoff, ported from rddensity.ado (rddensity 3.0, by Matias D.
# Cattaneo, Michael Jansson and Xinwei Ma, free software under the GNU General Public License,
# version 3, as is this port), with the two-sided p-value of Stata's bitesti.ado 4.2.1.

"""
    RDDensityBinomial

The binomial tests of [`rddensity`](@ref): for each window around the cutoff, its half-lengths
on the left and the right (`window_l`, `window_r`), the observations within it on each side
(`N_l`, `N_r`) and the two-sided p-value `pv` of the test that an observation in the window
falls below the cutoff with probability `bino_p`. Stata prints these and keeps no copy in `e()`.
"""
struct RDDensityBinomial
    window_l::Vector{Float64}
    window_r::Vector{Float64}
    N_l::Vector{Int}
    N_r::Vector{Int}
    pv::Vector{Float64}
    bino_p::Float64
end

# A window given as nothing, a positive number or a pair of positive numbers.
function window_pair(w, name)
    w === nothing && return nothing
    l, r = option_pair(w, name)
    (l <= 0 || r <= 0) && fail("$name: incorrectly specified (should be positive numbers)")
    return (l, r)
end

# rddensity.ado lines 582-672: the checks of the binomial options.
function check_binomial(bino_n, bino_nstep, bino_w, bino_wstep, bino_nw, bino_p)
    window_pair(bino_w, "bino_w()")
    bino_n < 0 && fail("bino_n(): incorrectly specified (should be a positive integer)")
    window_pair(bino_wstep, "bino_wstep()")
    bino_nstep < 0 && fail("bino_nstep(): incorrectly specified (should be a positive integer)")
    bino_nw <= 0 && fail("bino_nw(): incorrectly specified (should be a positive integer)")
    0 < bino_p < 1 || fail("bino_p(): incorrectly specified (should be between 0 and 1)")
    return nothing
end

# rddensity.ado lines 675-811: the windows, the observations in each, and bitesti's p-value.
# Distances are abs(x - c) below the cutoff and x - c at or above it, as Stata computes them.
function binomial_tests(S::DensitySample, h_l::Float64, h_r::Float64, bino_n::Integer, bino_nstep::Integer,
                        bino_w, bino_wstep, nw::Integer, bino_p::Float64)
    xs, c, Nl, Nr = S.xs, S.c, S.Nl, S.Nr
    XL(k) = abs(xs[Nl-k+1] - c)                     # the k-th nearest on each side
    XR(k) = xs[Nl+k] - c
    NL(d) = Nl - first_true(i -> abs(xs[i] - c) <= d, 1, Nl) + 1        # observations within d
    NR(d) = first_true(i -> xs[i] - c > d, Nl + 1, S.N) - Nl - 1
    L = fill(NaN, nw)
    R = fill(NaN, nw)

    # The first window: as given, or the narrowest holding bino_n observations on each side.
    w = window_pair(bino_w, "bino_w()")
    if w !== nothing
        L[1], R[1] = w
    else
        n = bino_n == 0 ? 20 : Int(bino_n)
        L[1] = max(XL(min(n, Nl)), XR(min(n, Nr)))
        R[1] = L[1]
    end

    # The others: in steps of bino_wstep, or of at least bino_nstep more observations on each
    # side, or by default in equal steps up to the bandwidth.
    wstep = window_pair(bino_wstep, "bino_wstep()")
    if nw > 1
        if wstep !== nothing
            for k in 1:nw-1
                L[k+1] = k * wstep[1] + L[1]
                R[k+1] = k * wstep[2] + R[1]
            end
        elseif bino_nstep != 0
            for j in 2:nw
                step = max(XL(min(NL(L[j-1]) + bino_nstep, Nl)) - L[j-1],
                           XR(min(NR(R[j-1]) + bino_nstep, Nr)) - R[j-1])
                L[j] = L[j-1] + step
                R[j] = R[j-1] + step
            end
        elseif L[1] >= h_l || R[1] >= h_r
            L, R = L[1:1], R[1:1]
        else
            for (W, h) in ((L, h_l), (R, h_r))
                inc = W[1] * nw > h ? (h - W[1]) / (nw - 1) : W[1]
                for k in 1:nw-1
                    W[k+1] = k * inc + W[1]
                end
            end
        end
    end

    nl = NL.(L)
    nr = NR.(R)
    pv = [nl[j] + nr[j] > 0 ? bitesti(nl[j] + nr[j], nl[j], bino_p) : 1.0 for j in eachindex(L)]
    return RDDensityBinomial(L, R, nl, nr, pv, bino_p)
end

# The first i in lo..hi where `pred` holds, for a predicate false then true along the range;
# hi + 1 if it never holds.
function first_true(pred, lo::Int, hi::Int)
    a, b = lo, hi + 1
    while a < b
        m = (a + b) >>> 1
        pred(m) ? (b = m) : (a = m + 1)
    end
    return a
end

# Stata's Binomial(n, k, p): the probability of k or more successes.
binomialtail(n::Int, k::Int, p::Float64) = k <= 0 ? 1.0 : k > n ? 0.0 : binomccdf(n, p, k - 1)

# bitesti.ado's LnBiDens: minus the log probability of k successes, missing (Inf) outside 0..n.
lnbidens(n::Int, k::Int, p::Float64) = (k < 0 || k > n) ? Inf : -binomlogpdf(n, p, k)

# bitesti.ado: the two-sided p-value of k successes in n trials with success probability p, the
# probability of the outcomes no more likely than k, summed over both tails.
function bitesti(n::Int, k::Int, p::Float64)
    kopp = oppotail(n, k, p)
    if kopp == -1 || kopp == n + 1                  # empty opposite tail
        return k > n * p ? binomialtail(n, k, p) : binomialtail(n, n - k, 1 - p)
    end
    k1, k2 = kopp === nothing ? (k, k) : minmax(k, kopp)
    return min(1.0, binomialtail(n, k2, p) + binomialtail(n, n - k1, 1 - p))
end

# bitesti.ado's OppoTail and Step: the k on the opposite tail whose probability is no more than
# that of the observed k while that of its neighbour toward the centre is more; `nothing` (Stata's
# missing) if the search fails.
function oppotail(n::Int, kobs::Int, pin::Float64)
    eps = 1e-7
    abs(pin - 0.5) < eps && return n - kobs
    pobs = lnbidens(n, kobs, pin)
    peps = pobs * eps
    flip = kobs > n * pin                           # make the opposite tail the upper one
    p, k = flip ? (1 - pin, n - kobs) : (pin, kobs)
    lo = floor(Int, n * p + eps)
    if k == lo
        lnbidens(n, k + 1, p) >= pobs - peps && return flip ? n - k - 1 : k + 1
        lo = k + 1
    end
    hi = n
    k2 = floor(Int, 2 * n * p - k + 0.5)
    p1, p2 = NaN, 2.0
    for _ in 0:100
        # Step: a guess by linear interpolation, then move the bracket.
        guess = p2 == 2 ? Float64(k2) : k2 - (p2 - pobs) / (p2 - p1)
        g = isfinite(guess) ? floor(Int, guess + 0.5) : typemax(Int)   # missing is above hi
        kk = g < lo ? lo : g > hi ? hi : g
        p1 = lnbidens(n, kk, p)
        if p1 < pobs
            k2 = kk + 1
            lo = k2
            p2 = lnbidens(n, k2, p)
        else
            k2 = kk
            hi = k2 - 1
            p2 = p1
            p1 = lnbidens(n, k2 - 1, p)
        end
        p1 < pobs && p2 >= pobs - peps && return flip ? n - k2 : k2
    end
    return nothing
end
