# Bandwidth selection for the manipulation test, ported from rdbwdensity.ado and rddensity_h()
# in rddensity 3.0, a Stata package by Matias D. Cattaneo, Michael Jansson and Xinwei Ma. It is
# free software under the GNU General Public License, version 3, and so is this port.

"""
    RDBwDensity

Result of [`rdbwdensity`](@ref), with the fields Stata leaves in `e()`: `c`, `p`, `N_l`, `N_r`,
`h` (the 4 x 3 matrix whose rows are the left density, the right density, their difference and
their sum, and whose columns are the bandwidth, the variance and the squared bias), `BW_b` and
`BW_c` (the preliminary bandwidths for the bias and the density), `runningvar`, `kernel`,
`fitmethod`, `vce` and `precision`. `masspoints` says whether the estimates were adjusted for
repeated values, and `xl_min`, `xl_max`, `xr_min`, `xr_max` give the range on each side.
"""
struct RDBwDensity
    c::Float64
    p::Int
    N_l::Int
    N_r::Int
    h::Matrix{Float64}
    BW_b::Float64
    BW_c::Float64
    runningvar::String
    kernel::Symbol
    fitmethod::Symbol
    vce::Symbol
    precision::Symbol
    masspoints::Bool
    xl_min::Float64
    xl_max::Float64
    xr_min::Float64
    xr_max::Float64
end

StatsAPI.nobs(r::RDBwDensity) = r.N_l + r.N_r

"""
    rdbwdensity(table, x; kw...)
    rdbwdensity(x::AbstractVector; kw...)

Bandwidths for the manipulation test of [`rddensity`](@ref): the MSE-optimal bandwidth for
the density on each side of the cutoff, for their difference and for their sum. A port of
Stata's `rdbwdensity` (rddensity 3.0); observations with a missing running variable are dropped.

Keywords, as Stata's options: `c = 0`, `p = 2` (1 to 7), `kernel = :triangular`
(`:epanechnikov`, `:uniform`), `fitselect = :unrestricted` (`:restricted` imposes equal
derivatives above the first on both sides), `vce = :jackknife` (`:plugin`), `regularize = true`,
`nlocalmin = 20 + p + 1`, `nuniquemin = 20 + p + 1`, `masspoints = true` and
`precision = :double` (`:single` reads the running variable as Stata's float).
"""
rdbwdensity(table, x::Union{Symbol,AbstractString}; kw...) =
    rdbwdensity(column(table, x); runningvar = String(x), kw...)

function rdbwdensity(x::AbstractVector; c::Real = 0, p::Integer = 2, kernel = :triangular,
                     fitselect = :unrestricted, vce = :jackknife, regularize::Bool = true,
                     nlocalmin::Integer = -1, nuniquemin::Integer = -1, masspoints::Bool = true,
                     precision = :double, runningvar::AbstractString = "x")
    xs = density_sample(x, precision)
    o = density_options(xs, Float64(c), Int(p), Int(p) + 1, kernel, fitselect, vce, precision)
    nlocalmin = nlocalmin < 0 ? 20 + o.p + 1 : Int(nlocalmin)
    nuniquemin = nuniquemin < 0 ? 20 + o.p + 1 : Int(nuniquemin)
    return bwdensity(xs, o.c, o.p, o.kernel, o.fitselect, o.vce, regularize, nlocalmin, nuniquemin,
                     masspoints, o.precision, String(runningvar))
end

# The running variable without missing values, read at the given precision.
function density_sample(x::AbstractVector, precision)
    keep = present!(fill(true, length(x)), x)
    xs = floats(x, keep)
    option_symbol(precision) === :single && (xs = stata_store(xs, :single))
    return xs
end

# The checks rddensity.ado and rdbwdensity.ado share, in their order, with their messages.
function density_options(x::Vector{Float64}, c::Float64, p::Int, q::Int, kernel, fitselect, vce, precision)
    precision = option_symbol(precision)
    precision in (:double, :single) || fail("precision(): incorrectly specified: options(single, double)")
    isempty(x) && fail("Not enough observations to perform calculations.")
    x_min, x_max = extrema(x)
    (c <= x_min || c >= x_max) && fail("c() should be set within the range of the running variable.")
    Nl = count(<(c), x)
    Nr = length(x) - Nl
    (Nl < 10 || Nr < 10) && fail("Not enough observations to perform calculations.")
    1 <= p <= 7 || fail("p() should be an integer value less or equal than 7.")
    p > q && fail("p() should be an integer value no larger than q().")
    kernel = kernelname(kernel)
    fitselect = option_symbol(fitselect)
    fitselect in (:restricted, :unrestricted) || fail("fitselect() incorrectly specified.")
    vce = option_symbol(vce)
    vce in (:jackknife, :plugin) || fail("vce() incorrectly specified.")
    return (; c, p, q, kernel, fitselect, vce, precision, Nl, Nr, x_min, x_max)
end

# rddensity_h(): the Hermite polynomial of order p.
function rddensity_h(x::Real, p::Int)
    p == 0 && return one(x)
    p == 1 && return x
    p == 2 && return x^2 - 1
    p == 3 && return x^3 - 3x
    p == 4 && return x^4 - 6x^2 + 3
    p == 5 && return x^5 - 10x^3 + 15x
    p == 6 && return x^6 - 15x^4 + 45x^2 - 15
    p == 7 && return x^7 - 21x^5 + 105x^3 - 105x
    p == 8 && return x^8 - 28x^6 + 210x^4 - 420x^2 + 105
    p == 9 && return x^9 - 36x^7 + 378x^5 - 1260x^3 + 945x
    return x^10 - 45x^8 + 630x^6 - 3150x^4 + 4725x^2 - 945
end

# rdbwdensity.ado, from the centring of the running variable to the end of the Mata block.
function bwdensity(x::AbstractVector{T}, c::Real, p::Int, kernel::Symbol, fitselect::Symbol,
                   vce::Symbol, regularize::Bool, nlocalmin::Int, nuniquemin::Int, masspoints::Bool,
                   precision::Symbol, runningvar::String) where {T<:AbstractFloat}
    N = length(x)
    Nl = count(<(c), x)
    Nr = N - Nl
    xl_min, xl_max = extrema(v for v in x if v < c)
    xr_min, xr_max = extrema(v for v in x if v >= c)
    X = sort!(stata_store(x .- c, precision))

    # Distinct values, which the regularisation uses even when the mass points are not adjusted.
    has_repeated = any(X[i+1] == X[i] for i in 1:N-1)
    if has_repeated
        XUnique, freqUnique, _, indexUnique = mata_unique(X)
    else
        XUnique, freqUnique, indexUnique = X, ones(Int, N), collect(1:N)
    end
    NUnique = length(XUnique)
    NlUnique = has_repeated ? count(<(0), XUnique) : Nl
    NrUnique = NUnique - NlUnique
    XLeftAbs = abs.(X[Nl:-1:1])
    XRight = X[Nl+1:N]
    XUniqueLeftAbs = abs.(XUnique[NlUnique:-1:1])
    XUniqueRight = XUnique[NlUnique+1:NUnique]
    masspoints_flag = has_repeated && masspoints

    # Preliminary bandwidths from a normal reference: b for the bias, c for the density.
    mu = sum(X) / N
    sd = sqrt(sample_var(X))
    z = -mu / sd
    fhatb = sd^(2p + 5) * normpdf(z) / (rddensity_h(z, p + 2) * normpdf(z))^2
    b = ((2p + 1) / 4 * fhatb * C_B[p] / N)^(1 / (2p + 5))
    fhatc = sd^(2p + 1) * normpdf(z) / (rddensity_h(z, p) * normpdf(z))^2
    cc = (1 / (2p) * fhatc * C_C[p] / N)^(1 / (2p + 1))

    if regularize
        maxabs = maximum(abs, XUnique)
        b = min(b, maxabs)
        cc = min(cc, maxabs)
        if nlocalmin > 0
            b = max(b, XLeftAbs[min(20 + p + 2 + 1, Nl)], XRight[min(20 + p + 2 + 1, Nr)])
            cc = max(cc, XLeftAbs[min(20 + p + 1, Nl)], XRight[min(20 + p + 1, Nr)])
        end
        if nuniquemin > 0
            b = max(b, XUniqueLeftAbs[min(20 + p + 2 + 1, NlUnique)], XUniqueRight[min(20 + p + 2 + 1, NrUnique)])
            cc = max(cc, XUniqueLeftAbs[min(20 + p + 1, NlUnique)], XUniqueRight[min(20 + p + 1, NrUnique)])
        end
    end

    # The density fits: of order p + 2 within b for the bias, of order p within c for the variance.
    Ytemp = T.(0:N-1) ./ (N - 1)
    masspoints_flag && (Ytemp = mata_rep(Ytemp[indexUnique], freqUnique))
    inb = [-b <= v <= b for v in X]
    inc = [-cc <= v <= cc for v in X]
    Nlb = count(v -> -b <= v < 0, X)
    Nlc = count(v -> -cc <= v < 0, X)
    fV_b = rddensity_fv(Ytemp[inb], X[inb], Nl, Nr, Nlb, count(inb) - Nlb, b, b, p + 2, p + 1,
                        kernel, fitselect, vce, masspoints_flag)
    fV_c = rddensity_fv(Ytemp[inc], X[inc], Nl, Nr, Nlc, count(inc) - Nlc, cc, cc, p, 1,
                        kernel, fitselect, vce, masspoints_flag)

    h = zeros(T, 4, 3)
    h[:, 2] = N * cc * fV_c[:, 2]
    if fitselect === :unrestricted
        h[1, 3] = fV_b[1, 3] * BSQ_P[kernel][p]^(1 / 2) * (-1)^p * factorial(p + 1)
        h[2, 3] = fV_b[2, 3] * BSQ_P[kernel][p]^(1 / 2) * factorial(p + 1)
    else
        k = 1:p+2
        Psi = PSI[k, k]
        vplus = SPLUS[kernel][k, p+3]
        Splus = SPLUS[kernel][k, k]
        S = mata_invsym(fV_c[2, 1] * Splus + fV_c[1, 1] * (Psi * Splus * Psi))
        B = fV_b[1, 3] * S[1:2, :] * (fV_c[1, 1] * (-1)^(p + 1) * (Psi * vplus) + fV_c[2, 1] * vplus)
        h[1, 3] = B[1]
        h[2, 3] = B[2]
    end
    h[3, 3] = h[2, 3] - h[1, 3]
    h[4, 3] = h[2, 3] + h[1, 3]
    h[:, 3] .= h[:, 3] .^ 2
    # The MSE-optimal bandwidth. A bias of zero makes it infinite; in the restricted model with an
    # odd p the bias of the sum of the densities is zero in exact arithmetic and comes out as 0
    # or as a rounding residue of 1e-34. Mata divides by zero to a missing value, which the
    # regularisation below sets to 0 and then raises to the nlocalmin-th observation, the
    # narrowest bandwidth allowed; the residue gives the widest. Here, as in the R version, a zero
    # bias gives the widest bandwidth either way.
    for i in 1:4
        h[i, 1] = h[i, 3] == 0 && h[i, 2] > 0 ? Inf :
                  mata_pow((1 / (2p)) * mata_div(h[i, 2], h[i, 3]) * (1 / N), 1 / (2p + 1))
    end

    if regularize
        for i in 1:4
            if h[i, 2] < 0
                h[i, 1] = 0
                h[i, 2] = NaN
            end
            isnan(h[i, 1]) && (h[i, 1] = 0)
        end
        # Not beyond the range of the data.
        h[1, 1] = min(h[1, 1], abs(XUnique[1]))
        h[2, 1] = min(h[2, 1], XUnique[NUnique])
        h[3, 1] = min(h[3, 1], max(abs(XUnique[1]), XUnique[NUnique]))
        h[4, 1] = min(h[4, 1], max(abs(XUnique[1]), XUnique[NUnique]))
        # At least nlocalmin observations and nuniquemin distinct values on each side.
        for (count_, left, right, nl, nr) in ((nlocalmin, XLeftAbs, XRight, Nl, Nr),
                                              (nuniquemin, XUniqueLeftAbs, XUniqueRight, NlUnique, NrUnique))
            count_ > 0 || continue
            hlMin = left[min(nl, count_)]
            hrMin = right[min(nr, count_)]
            h[1, 1] = max(h[1, 1], hlMin)
            h[2, 1] = max(h[2, 1], hrMin)
            h[3, 1] = max(h[3, 1], hlMin, hrMin)
            h[4, 1] = max(h[4, 1], hlMin, hrMin)
        end
    end

    return RDBwDensity(c, p, Nl, Nr, Float64.(h), b, cc, runningvar, kernel, fitselect, vce, precision,
                       masspoints_flag, xl_min, xl_max, xr_min, xr_max)
end
