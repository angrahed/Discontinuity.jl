# The local-polynomial density estimator on each side of the cutoff, ported from rddensity_fv()
# in rddensity 3.0 (rddensity_fun.do), a Stata package by Matias D. Cattaneo, Michael Jansson
# and Xinwei Ma. It is free software under the GNU General Public License, version 3, and so is
# this port.

# rddensity_fv(): the local-polynomial fit of order p of the empirical distribution function Y
# on the running variable X (centred at the cutoff, sorted, the Nlh left observations first),
# each side within its own bandwidth. Returns the 4 x 3 matrix whose rows are the left and right
# densities, their difference and their sum, and whose columns are the estimate, its variance
# and the coefficient of the s-th power (rdbwdensity's bias term).
function rddensity_fv(Y::AbstractVector{T}, X::AbstractVector{T}, Nl::Int, Nr::Int, Nlh::Int, Nrh::Int,
                      hl::Real, hr::Real, p::Int, s::Int, kernel::Symbol, fitselect::Symbol,
                      vce::Symbol, masspoints::Bool) where {T<:AbstractFloat}
    N = Nl + Nr
    Nh = Nlh + Nrh
    left = 1:Nlh
    right = Nlh+1:Nh
    Xl = X[left]
    Xr = X[right]

    # Kernel weights without the 1/h and the kernel constants, which cancel (the restricted
    # model, whose columns the two sides share, has one bandwidth).
    W = ones(T, Nh)
    if kernel === :triangular
        W[left] .+= Xl ./ hl
        W[right] .-= Xr ./ hr
    elseif kernel === :epanechnikov
        W[left] .-= (Xl ./ hl) .^ 2
        W[right] .-= (Xr ./ hr) .^ 2
    end

    # The design. Restricted: one slope on each side, the rest shared. Unrestricted: columns in
    # pairs (left, right) for the powers 1, 0, 2, ..., p.
    if fitselect === :restricted
        Xp = zeros(T, Nh, p + 2)
        Xp[left, 1] = Xl
        Xp[right, 2] = Xr
        Xp[:, 3] .= 1
        Xpow = copy(X)
        for j in 2:p
            Xpow = Xpow .* X
            Xp[:, j+2] = Xpow
        end
    else
        Xp = zeros(T, Nh, 2 * (p + 1))
        Xp[left, 1] = Xl
        Xp[right, 2] = Xr
        Xp[left, 3] .= 1
        Xp[right, 4] .= 1
        Xlpow = copy(Xl)
        Xrpow = copy(Xr)
        for j in 2:p
            Xlpow = Xlpow .* Xl
            Xrpow = Xrpow .* Xr
            Xp[left, 2j+1] = Xlpow
            Xp[right, 2j+2] = Xrpow
        end
    end

    # The weighted least-squares fit. rddensity_fv inverts Xp'WXp with invsym(); with raw powers
    # of X that loses about as many digits as the condition number has (eight by p = 4, all of
    # them by p = 7 in rdbwdensity's fit of order p + 2). A QR factorisation of sqrt(W) Xp gives
    # Stata's numbers where they are accurate and the right ones where they are not. A design of
    # deficient rank, which invsym() answers with a generalised inverse, takes Mata's route.
    A = sqrt.(W) .* Xp
    F = qr(A)
    if all(abs(F.R[k, k]) > 1e-13 * norm(view(A, :, k)) for k in axes(A, 2))
        sw = sqrt.(W)
        b = F \ (sw .* Y)
        Rinv = inv(UpperTriangular(F.R))
        Sinv12 = Rinv * Rinv[1:2, :]'                   # columns 1 and 2 of inv(Xp'WXp)
    else
        Sinv = mata_invsym(crossw(Xp, W, Xp))
        b = Sinv * crossw(Xp, W, Y)
        Sinv12 = Sinv[:, 1:2]
    end

    out = zeros(T, 4, 3)
    out[:, 1] = [b[1], b[2], b[2] - b[1], b[2] + b[1]]
    if fitselect === :restricted
        out[:, 3] = [b[s+2], b[s+2], 0, 2 * b[s+2]]
    else
        out[:, 3] = [b[2s+1], b[2s+2], b[2s+2] - b[2s+1], b[2s+2] + b[2s+1]]
    end

    if vce === :jackknife
        V = rddensity_jackknife(Xp .* W, X, N, Sinv12, masspoints)
    elseif fitselect === :unrestricted
        varv = VARV0[kernel][p]
        V = [out[1, 1]*varv/(N*hl) 0; 0 out[2, 1]*varv/(N*hr)]
    else
        V = plugin_restricted(out[1, 1], out[2, 1], p, kernel, N, hl)
    end

    out[:, 2] = [V[1, 1], V[2, 2], ([-1.0 1.0]*V*[-1.0, 1.0])[1], ([1.0 1.0]*V*[1.0, 1.0])[1]]
    return out
end

# rddensity_fv, vce(jackknife): the leave-one-out influence of each observation on the fit, from
# the sums of X^j K(X/h) over the observations to its right. With mass points the sums run over
# the distinct values, and each value's other observations are added back. The variance of the
# two slopes is Sinv[1:2, :] L'L Sinv[:, 1:2], formed as M'M with M = L Sinv[:, 1:2].
function rddensity_jackknife(XpW::AbstractMatrix{T}, X::AbstractVector{T}, N::Int, Sinv12::AbstractMatrix{T},
                             masspoints::Bool) where {T<:AbstractFloat}
    if masspoints
        _, freq, first, last = mata_unique(X)
        XpWUnique = zeros(T, length(freq), size(XpW, 2))
        for g in eachindex(freq)
            XpWUnique[g, :] = first[g] == last[g] ? XpW[first[g], :] : vec(sum(XpW[first[g]:last[g], :]; dims = 1))
        end
        M = ((tailsums(XpWUnique) .+ (freq .- 1) .* XpW[first, :]) ./ (N - 1)) * Sinv12
        return crossw(M, T.(freq), M)
    end
    M = (tailsums(XpW) ./ (N - 1)) * Sinv12
    return M' * M
end

# rddensity_fv, vce(plugin) in the restricted model: the asymptotic variance from the kernel
# constants, with the two densities in place of the unknown ones.
function plugin_restricted(fl::Real, fr::Real, p::Int, kernel::Symbol, N::Int, hl::Real)
    k = 1:p+2
    Psi = PSI[k, k]
    Splus = SPLUS[kernel][k, k]
    Gplus = GPLUS[kernel][k, k]
    S = mata_invsym(fr * Splus + fl * (Psi * Splus * Psi))
    return S[1:2, :] * (fr^3 * Gplus + fl^3 * (Psi * Gplus * Psi)) * S[:, 1:2] / (N * hl)
end
