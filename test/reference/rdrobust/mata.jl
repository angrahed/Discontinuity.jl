# The Mata functions of rdrobust 11.1.1 (rdrobust_functions.do): residuals, the meat of the
# sandwich with its cluster variants, and the pilot fits of bandwidth selection.
# Ported from the Stata package rdrobust by Calonico, Cattaneo, Farrell and Titiunik (GPL-3).

const SQRT_EPS = sqrt(eps(1.0))

# Mata's missing value is NaN here; a division by zero, which Mata also makes missing, gives
# ±Inf, so both count as missing. Mata's min() and max() skip missing values.
ismiss(v::Real) = isnan(v) || isinf(v)
mmin(vs::Real...) = (r = [v for v in vs if !ismiss(v)]; isempty(r) ? NaN : minimum(r))
mmax(vs::Real...) = (r = [v for v in vs if !ismiss(v)]; isempty(r) ? NaN : maximum(r))

# Mata's rank(): singular values above epsilon(1) * rows(A) * max(singular values).
function mata_rank(A::AbstractMatrix{Float64})
    S = svdvals(Matrix(A))
    isempty(S) && return 0
    return count(>(eps(1.0) * size(A, 1) * maximum(S)), S)
end

# Mata's invsym() of a matrix of full rank is its inverse.
symmetric_inverse(A::AbstractMatrix{Float64}) = inv(Symmetric(Matrix(A), :L))

# The columns 1, u, u², ..., u^o of the local polynomial, u = x - c (Mata builds them by
# successive multiplication, so the powers round as they do here).
function vandermonde(x::AbstractVector{Float64}, c::Float64, o::Int)
    R = ones(length(x), o + 1)
    @inbounds for j in 2:o+1, i in eachindex(x)
        R[i, j] = R[i, j-1] * (x[i] - c)
    end
    return R
end

# rdrobust_res(): the residuals the variance is built from, one column for the outcome, then
# the treatment (fuzzy designs) and each covariate. Nearest-neighbour residuals need the rows
# sorted by x, with `dups` the number of rows sharing each row's x and `dupsid` the row's
# place among them.
function rd_res(X::AbstractVector{Float64}, y::AbstractVector{Float64}, T::AbstractVector{Float64},
                Z::AbstractMatrix{Float64}, m::AbstractMatrix{Float64}, hii::AbstractVector{Float64},
                vce::Symbol, matches::Int, dups::AbstractVector{Int}, dupsid::AbstractVector{Int}, d::Int)
    n = length(y)
    dT = isempty(T) ? 0 : 1
    dZ = size(Z, 2)
    res = Matrix{Float64}(undef, n, 1 + dT + dZ)
    if vce === :nn
        for pos in 1:n
            rpos = dups[pos] - dupsid[pos]
            lpos = dupsid[pos] - 1
            while lpos + rpos < min(matches, n - 1)
                if pos - lpos - 1 <= 0
                    rpos += dups[pos+rpos+1]
                elseif pos + rpos + 1 > n
                    lpos += dups[pos-lpos-1]
                else
                    dleft = X[pos] - X[pos-lpos-1]
                    dright = X[pos+rpos+1] - X[pos]
                    tol = max(dleft, dright) * SQRT_EPS
                    if dleft - dright > tol
                        rpos += dups[pos+rpos+1]
                    elseif dright - dleft > tol
                        lpos += dups[pos-lpos-1]
                    else
                        rpos += dups[pos+rpos+1]
                        lpos += dups[pos-lpos-1]
                    end
                end
            end
            lo, hi = pos - lpos, pos + rpos
            Ji = hi - lo
            f = sqrt(Ji / (Ji + 1))
            res[pos, 1] = f * (y[pos] - (sum(@view y[lo:hi]) - y[pos]) / Ji)
            if dT == 1
                res[pos, 2] = f * (T[pos] - (sum(@view T[lo:hi]) - T[pos]) / Ji)
            end
            for i in 1:dZ
                res[pos, 1+dT+i] = f * (Z[pos, i] - (sum(@view Z[lo:hi, i]) - Z[pos, i]) / Ji)
            end
        end
    else
        w = vce === :hc0 ? fill(1.0, n) :
            vce === :hc1 ? fill(sqrt(n / (n - d)), n) :
            vce === :hc2 ? sqrt.(1 ./ (1 .- hii)) : 1 ./ (1 .- hii)
        res[:, 1] .= w .* (y .- m[:, 1])
        dT == 1 && (res[:, 2] .= w .* (T .- m[:, 2]))
        for i in 1:dZ
            res[:, 1+dT+i] .= w .* (Z[:, i] .- m[:, 1+dT+i])
        end
    end
    return res
end

# The rows of each cluster: the clusters in ascending order of their codes, and for each the
# rows (in their own order) that belong to it. Mata's panelsetup() over the sorted codes.
function clustergroups(C::AbstractVector{Int})
    perm = sortperm(C)
    groups = Vector{Vector{Int}}()
    i = 1
    while i <= length(perm)
        j = i
        while j < length(perm) && C[perm[j+1]] == C[perm[i]]
            j += 1
        end
        push!(groups, perm[i:j])
        i = j + 1
    end
    return groups
end

# rdrobust_vce(): the meat M of the sandwich invG * M * invG. Without clusters the residuals
# carry their HC weights already. With clusters, `crmethod` is :cr1 (the finite-sample
# correction), :crv2 (Bell and McCaffrey) or :crv3 (Pustejovsky and Tipton); `invG` and
# `sqrtRX` (R .* sqrt(W)) serve the last two. `k_override` replaces the number of columns
# in CR1's correction when positive.
function rd_vce(d::Int, s::AbstractVector{Float64}, RX::AbstractMatrix{Float64}, res::AbstractMatrix{Float64},
                C::AbstractVector{Int}, crmethod::Symbol, invG, sqrtRX, k_override::Int)
    k = size(RX, 2)
    if isempty(C)
        r = d == 0 ? res[:, 1] : res * s
        return quadcross(RX, r .* r, RX)
    end
    n = length(C)
    groups = clustergroups(C)
    g = length(groups)
    M = zeros(k, k)
    if crmethod === :crv3 && invG !== nothing
        G = symmetric_inverse(invG)
        for rows in groups
            if sqrtRX !== nothing
                sRX = sqrtRX[rows, :]
                L = quadcross(sRX, sRX)
                ufun = e -> vec(quadcross(sRX, sRX[:, 1] .* e))
            else
                RXg = RX[rows, :]
                L = quadcross(RXg, RXg)
                ufun = e -> vec(quadcross(RXg, e))
            end
            GmL = G - L
            Mg = mata_rank(GmL) == k ? symmetric_inverse(GmL) : zeros(k, k)
            sv = zeros(k)
            for l in 1:1+d
                u = ufun(res[rows, l])
                score = u + L * (Mg * u)
                sv .+= (d == 0 ? 1.0 : s[l]) .* score
            end
            M .+= sv * sv'
        end
        return M
    end
    if crmethod === :crv2 && invG !== nothing
        Chalf = cholesky(Symmetric(Matrix(invG), :L)).L        # L * L' = invG
        for rows in groups
            if sqrtRX !== nothing
                sRX = sqrtRX[rows, :]
                L = quadcross(sRX, sRX)
                ufun = e -> vec(quadcross(sRX, sRX[:, 1] .* e))
            else
                RXg = RX[rows, :]
                L = quadcross(RXg, RXg)
                ufun = e -> vec(quadcross(RXg, e))
            end
            F = Symmetric(Chalf' * L * Chalf)
            E = eigen(F)
            sigma2 = max.(E.values, 0.0)
            coef_ = [s2 < 1e-14 ? 0.0 : (1 / sqrt(max(1 - s2, 1e-8)) - 1) / s2 for s2 in sigma2]
            sv = zeros(k)
            for l in 1:1+d
                u = ufun(res[rows, l])
                adj = E.vectors * (coef_ .* (E.vectors' * (Chalf' * u)))
                score = u + L * (Chalf * adj)
                sv .+= (d == 0 ? 1.0 : s[l]) .* score
            end
            M .+= sv * sv'
        end
        return M
    end
    w = ((n - 1) / (n - (k_override > 0 ? k_override : k))) * (g / (g - 1))
    for rows in groups
        sv = zeros(k)
        for l in 1:1+d
            sv .+= vec(quadcross(RX[rows, :], (d == 0 ? 1.0 : s[l]) .* res[rows, l]))
        end
        M .+= sv * sv'
    end
    return w .* M
end

# rdrobust_vce_qq_cluster(): the meat of the bias-corrected variance under CR2 or CR3 when
# h and b differ. The sandwich uses Q (the mixed-bandwidth matrix), the leverage comes from
# the regression of order q at bandwidth b.
function rd_vce_qq_cluster(Q::AbstractMatrix{Float64}, Rq::AbstractMatrix{Float64}, Wb::AbstractVector{Float64},
                           invGq::AbstractMatrix{Float64}, res::AbstractMatrix{Float64}, C::AbstractVector{Int},
                           d::Int, s::AbstractVector{Float64}, crmethod::Symbol)
    k = size(Q, 2)
    kR = size(Rq, 2)
    M = zeros(k, k)
    Gq = symmetric_inverse(invGq)
    for rows in clustergroups(C)
        Qg = Q[rows, :]
        Rg = Rq[rows, :]
        Wg = Wb[rows]
        sR = Rg .* sqrt.(Wg)
        L = quadcross(sR, sR)
        P = quadcross(Qg, Rg)
        simple = false
        Lambda = zeros(0, 0)
        Mg = zeros(0, 0)
        if crmethod === :crv2
            E = eigen(Symmetric(L))
            sigma = sqrt.(max.(E.values, 0.0))
            keep = sigma .> maximum(sigma) * 1e-10
            if !any(keep)
                simple = true
            else
                Vr = E.vectors[:, keep]
                sig = sigma[keep]
                Tm = Diagonal(sig) * (Vr' * invGq * Vr) * Diagonal(sig)
                Tm = 0.5 .* (Tm .+ Tm')
                Et = eigen(Symmetric(Tm))
                tau = clamp.(Et.values, 0.0, 1 - 1e-10)
                gam = 1 ./ sqrt.(1 .- tau) .- 1
                A = (Vr ./ sig') * Et.vectors
                Lambda = A * (gam .* A')
            end
        else
            GmL = Gq - L
            Mg = mata_rank(GmL) == kR ? symmetric_inverse(GmL) : zeros(kR, kR)
        end
        sv = zeros(k)
        for l in 1:1+d
            e = res[rows, l]
            uQ = vec(quadcross(Qg, e))
            score = if simple
                uQ
            else
                uq = vec(quadcross(Rg, Wg .* e))
                crmethod === :crv2 ? uQ + P * (Lambda * uq) : uQ + P * (Mg * uq)
            end
            sv .+= (d == 0 ? 1.0 : s[l]) .* score
        end
        M .+= sv * sv'
    end
    return M
end

# What rdrobust_bw() needs of one side of the cutoff: the data (standardised or not), sorted
# by x where the nearest-neighbour residuals need it.
struct BWSide
    Y::Vector{Float64}
    X::Vector{Float64}
    T::Vector{Float64}           # empty in a sharp design (or when bandwidths are chosen as if sharp)
    Z::Matrix{Float64}           # no columns without covariates
    C::Vector{Int}               # empty without clusters
    W::Vector{Float64}           # empty without weights
    dups::Vector{Int}
    dupsid::Vector{Int}
end

# The settings every pilot fit shares.
struct BWSettings
    vce::Symbol                  # :nn or :hc0 to :hc3 (:hc0 under clusters)
    crmethod::Symbol             # :none, :cr1, :crv2 or :crv3
    nnmatch::Int
    kernel::Symbol
    covs_drop_coll::Int          # 0 cholinv, 1 invsym, 2 pinv
end

function weighted_inverse(R::AbstractMatrix{Float64}, w::AbstractVector{Float64})
    G = quadcross(R, w, R)
    inv_ = cholinv(G)
    return inv_ === nothing ? mata_pinv(G) : inv_
end

# The covariate coefficients of the pilot and main fits: (Z'WZ - U'iG U)^-1 (Z'WY - U'iG U).
function covariate_coefficients(ZWZ::AbstractMatrix{Float64}, ZWY::AbstractMatrix{Float64}, coll::Int)
    if coll == 0
        inv_ = cholinv(ZWZ)
        inv_ === nothing && return fill(NaN, size(ZWY))
        return inv_ * ZWY
    elseif coll == 1
        return invsym(ZWZ) * ZWY
    end
    return mata_pinv(ZWZ) * ZWY
end

# Mata's invsym(): a generalised inverse of a symmetric matrix. Taking the columns in order,
# it drops each that is collinear with those kept before it (its residual, given them, at most
# 1e-13 of its own diagonal), and returns the inverse over the kept ones with zeros elsewhere.
function invsym(A::AbstractMatrix{Float64})
    n = size(A, 1)
    S = Matrix{Float64}(Symmetric(Matrix(A), :L))
    kept = Int[]
    for k in 1:n
        d0 = S[k, k]
        d0 > 0 || continue
        r = isempty(kept) ? d0 : d0 - dot(S[kept, k], S[kept, kept] \ S[kept, k])
        r > 1e-13 * d0 && push!(kept, k)
    end
    out = zeros(n, n)
    isempty(kept) || (out[kept, kept] = inv(Symmetric(S[kept, kept])))
    return out
end

# rdrobust_bw(): for a pilot of order o and derivative nu, with the variance fitted at h_V and
# the bias at h_B, returns (V, B, R, rate). `cache` keeps the fit at h_V, which depends on
# (o, nu) only, across the calls of one selection.
function rd_bw(side::BWSide, c::Float64, o::Int, nu::Int, o_B::Int, h_V::Float64, h_B::Float64,
               scale::Float64, set::BWSettings, cache::Dict{Tuple{Int,Int},Any})
    undefined = (NaN, NaN, NaN, 1 / (2o + 3))
    dT = isempty(side.T) ? 0 : 1
    dZ = size(side.Z, 2)
    hasC = !isempty(side.C)
    hasW = !isempty(side.W)
    key = (o, nu)
    if haskey(cache, key)
        V_V, BConst, s = cache[key]
        isnan(V_V) && return undefined
    else
        V_V, BConst, s = bw_variance(side, c, o, nu, h_V, set)
        cache[key] = (V_V, BConst, s)
        isnan(V_V) && return undefined
    end

    (ismiss(h_B) || h_B <= 0) && return undefined
    w = kweight(side.X, c, h_B, set.kernel)
    hasW && (w .*= side.W)
    ind = findall(>(0), w)
    eY = side.Y[ind]; eX = side.X[ind]; eW = w[ind]
    length(unique(eX)) < o_B + 1 && return undefined
    R_B = vandermonde(eX, c, o_B)
    invG_B = weighted_inverse(R_B, eW)
    eT = dT == 1 ? side.T[ind] : Float64[]
    eZ = side.Z[ind, :]
    D_B = hcat(eY, dT == 1 ? eT : zeros(length(ind), 0), eZ)
    eC = hasC ? side.C[ind] : Int[]
    beta_B = invG_B * quadcross(R_B .* eW, D_B)
    BWreg = 0.0
    if scale > 0
        hii = Float64[]
        predicts = zeros(0, 0)
        if set.vce in (:hc0, :hc1, :hc2, :hc3)
            predicts = R_B * beta_B
            set.vce in (:hc2, :hc3) && (hii = vec(sum((R_B * invG_B) .* (R_B .* eW); dims = 2)))
        end
        dups = set.vce === :nn ? side.dups[ind] : Int[]
        dupsid = set.vce === :nn ? side.dupsid[ind] : Int[]
        res_B = rd_res(eX, eY, eT, eZ, predicts, hii, set.vce, set.nnmatch, dups, dupsid, o_B + 1)
        cr2 = set.crmethod in (:crv2, :crv3)
        sqrtRX = cr2 ? R_B .* sqrt.(eW) : nothing
        V_B = (invG_B * rd_vce(dT + dZ, s, R_B .* eW, res_B, eC, set.crmethod, cr2 ? invG_B : nothing,
                               sqrtRX, 0) * invG_B)[o+2, o+2]
        BWreg = 3 * BConst^2 * V_B
    end
    B = sqrt(2 * (o + 1 - nu)) * BConst * dot(s, beta_B[o+2, :])
    V = (2nu + 1) * h_V^(2nu + 1) * V_V
    R = scale * (2 * (o + 1 - nu)) * BWreg
    return (V, B, R, 1 / (2o + 3))
end

# The fit at h_V of rdrobust_bw(): the variance of the nu-th coefficient, the constant of its
# leading bias and the weights s that combine outcome, treatment and covariates.
function bw_variance(side::BWSide, c::Float64, o::Int, nu::Int, h_V::Float64, set::BWSettings)
    dT = isempty(side.T) ? 0 : 1
    dZ = size(side.Z, 2)
    w = kweight(side.X, c, h_V, set.kernel)
    isempty(side.W) || (w .*= side.W)
    ind = findall(>(0), w)
    eY = side.Y[ind]; eX = side.X[ind]; eW = w[ind]
    length(unique(eX)) < o + 1 && return (NaN, NaN, [1.0])
    R_V = vandermonde(eX, c, o)
    invG_V = weighted_inverse(R_V, eW)
    s = [1.0]
    eT = dT == 1 ? side.T[ind] : Float64[]
    eZ = side.Z[ind, :]
    D_V = hcat(eY, dT == 1 ? eT : zeros(length(ind), 0), eZ)
    gamma = zeros(0, 0)
    if dZ > 0
        colsZ = (2 + dT):(1 + dT + dZ)
        U = quadcross(R_V .* eW, D_V)
        ZWD = quadcross(eZ, eW, D_V)
        UiGU = quadcross(U[:, colsZ], invG_V * U)
        ZWZ = ZWD[:, colsZ] - UiGU[:, colsZ]
        ZWY = ZWD[:, 1:1+dT] - UiGU[:, 1:1+dT]
        gamma = covariate_coefficients(ZWZ, ZWY, set.covs_drop_coll)
        s = vcat(1.0, -gamma[:, 1])
    end
    eC = isempty(side.C) ? Int[] : side.C[ind]
    beta_V = invG_V * quadcross(R_V .* eW, D_V)
    if dZ == 0 && dT == 1
        tau_Y = factorial(nu) * beta_V[nu+1, 1]
        tau_T = factorial(nu) * beta_V[nu+1, 2]
        s = [1 / tau_T, -(tau_Y / tau_T^2)]
    elseif dZ > 0 && dT == 1
        colsZ = (2 + dT):(1 + dT + dZ)
        s_T = vcat(1.0, -gamma[:, 2])
        tau_Y = factorial(nu) * dot(s, vcat(beta_V[nu+1, 1], beta_V[nu+1, colsZ]))
        tau_T = factorial(nu) * dot(s_T, vcat(beta_V[nu+1, 2], beta_V[nu+1, colsZ]))
        s = vcat(1 / tau_T, -(tau_Y / tau_T^2), -(1 / tau_T) .* gamma[:, 1] .+ (tau_Y / tau_T^2) .* gamma[:, 2])
    end
    hii = Float64[]
    predicts = zeros(0, 0)
    if set.vce in (:hc0, :hc1, :hc2, :hc3)
        predicts = R_V * beta_V
        set.vce in (:hc2, :hc3) && (hii = vec(sum((R_V * invG_V) .* (R_V .* eW); dims = 2)))
    end
    dups = set.vce === :nn ? side.dups[ind] : Int[]
    dupsid = set.vce === :nn ? side.dupsid[ind] : Int[]
    res_V = rd_res(eX, eY, eT, eZ, predicts, hii, set.vce, set.nnmatch, dups, dupsid, o + 1)
    cr2 = set.crmethod in (:crv2, :crv3)
    sqrtRX = cr2 ? R_V .* sqrt.(eW) : nothing
    V_V = (invG_V * rd_vce(dT + dZ, s, R_V .* eW, res_V, eC, set.crmethod, cr2 ? invG_V : nothing,
                           sqrtRX, 0) * invG_V)[nu+1, nu+1]
    v = vec(quadcross(R_V .* eW, ((eX .- c) ./ h_V) .^ (o + 1)))
    BConst = h_V^nu * (invG_V * v)[nu+1]
    return (V_V, BConst, s)
end
