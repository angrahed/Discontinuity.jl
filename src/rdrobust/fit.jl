# Local-polynomial fits on one side of the cutoff, in the basis r = (x - c)/h. Each quantity is
# a sum over the rows 1:n(h) that the bandwidth weights, taken in one pass: the moments Σ w r^k
# that fill the Gram matrix (a Hankel matrix, so a fit of any order up to K/2 reads its matrix
# from the same moments), Σ w r^k D for the right-hand sides, and for the variance Σ w² e² r^k
# or the same sums by cluster. The scaled basis makes Stata's standardisation of x and y
# unnecessary: the bandwidth selectors are unchanged by a change of units.

struct Moments
    h::Float64
    n::Int                       # rows with positive weight
    m::Vector{Float64}           # m[k+1] = Σ w r^k, k = 0:K
    T::Matrix{Float64}           # T[k+1, v] = Σ w r^k D[v], k = 0:o
    DD::Matrix{Float64}          # Σ w D D' (needed with covariates), else 0×0
end

function moments(s::Side, kern::RDKernel, h::Float64, K::Int, o::Int; cross::Bool = false)
    n = window(s, kern, h)
    nv = size(s.D, 1)
    m = zeros(K + 1)
    T = zeros(o + 1, nv)
    DD = cross ? zeros(nv, nv) : zeros(0, 0)
    weighted = !isempty(s.fw)
    @inbounds for i in 1:n
        w = kernelweight(kern, s.a[i] / h) / h
        weighted && (w = s.fw[i] * w)
        r = s.u[i] / h
        p = w
        for k in 0:K
            m[k+1] += p
            if k <= o
                for v in 1:nv
                    T[k+1, v] += p * s.D[v, i]
                end
            end
            p *= r
        end
        if cross
            for b in 1:nv, a in 1:nv
                DD[a, b] += w * s.D[a, i] * s.D[b, i]
            end
        end
    end
    return Moments(h, n, m, T, DD)
end

hankel(m::AbstractVector{Float64}, o::Int) = [m[i+j-1] for i in 1:o+1, j in 1:o+1]

# The row's weight at bandwidth h: zero outside the window.
@inline function rowweight(s::Side, kern::RDKernel, h::Float64, i::Int)
    a = s.a[i] / h
    inside(kern, a) || return 0.0
    w = kernelweight(kern, a) / h
    return isempty(s.fw) ? w : s.fw[i] * w
end

"""
A fit of order o at bandwidth h, in the scaled basis: `beta[k+1, v]` is the coefficient of
r^k for variable v, so the coefficient of (x - c)^k is `beta[k+1, v] / h^k`.
"""
struct LPFit
    o::Int
    h::Float64
    n::Int
    invG::Matrix{Float64}
    beta::Matrix{Float64}
end

# Mata's cholinv, and where Stata allows it (the pilot fits) its pinv when cholinv fails.
function lpfit(M::Moments, o::Int, vars::AbstractVector{Int}; fallback::Bool)
    G = hankel(M.m, o)
    iG = cholinv(G)
    if iG === nothing
        fallback || return nothing
        iG = mata_pinv(G)
    end
    return LPFit(o, M.h, M.n, iG, iG * M.T[1:o+1, vars])
end

# The coefficient of (x - c)^k for the fit's variable v.
coefficient(F::LPFit, k::Int, v::Int) = F.beta[k+1, v] / F.h^k

# A matrix in the scaled basis of bandwidth h, back in powers of (x - c): V[a, b] / h^(a+b).
function unscale(Vs::AbstractMatrix{Float64}, h::Float64)
    return [Vs[a, b] / h^(a + b - 2) for a in axes(Vs, 1), b in axes(Vs, 2)]
end

# The covariates' coefficients from the sums at bandwidth h of one or both sides
# (rdrobust.ado, lines 941 to 954): (Z'WZ - U'G⁻¹U)⁻¹ (Z'WY - U'G⁻¹U), the variables in `vars`
# ordered outcome, treatment, covariates.
function covariateparts(M::Moments, F::LPFit, vars::AbstractVector{Int}, ny::Int)
    U = M.T[1:F.o+1, vars]
    ZWD = M.DD[vars[ny+1:end], vars]
    colsZ = ny+1:length(vars)
    UiGU = U[:, colsZ]' * (F.invG * U)
    return ZWD[:, colsZ] - UiGU[:, colsZ], ZWD[:, 1:ny] - UiGU[:, 1:ny]
end

# ----------------------------------------------------------------------------------------
# Residuals

"""
The residuals the variance is built from, for rows 1:n, one row of the result for each of
`vars`. Nearest-neighbour residuals compare each row with its `matches` nearest neighbours
within rows 1:n (rows sharing an x all count); heteroskedasticity-robust ones are the fit's,
weighted as HC0 to HC3, the leverage of HC2 and HC3 taken from the fit `lev`.
"""
function residuals(s::Side, n::Int, vars::AbstractVector{Int}, est::NearestNeighbour, ::Any, ::Any, ::Any, ::Int)
    nv = length(vars)
    res = Matrix{Float64}(undef, nv, n)
    a = s.a; dups = s.dups; dupsid = s.dupsid; D = s.D
    # Every row of a run of equal x has the same neighbours: the run and the runs the search
    # below adds on either side. The window and its sums are therefore taken once a run, at
    # its first row, so that a mass point of m rows costs m and not m² (the sums are added in
    # the same order as row by row, and the residuals are the same to the last bit).
    total = zeros(nv)
    lo = hi = 0
    @inbounds for pos in 1:n
        if dupsid[pos] == 1 || pos == 1
            rpos = Int(dups[pos] - dupsid[pos])
            lpos = Int(dupsid[pos] - 1)
            while lpos + rpos < min(est.matches, n - 1)
                if pos - lpos - 1 <= 0
                    rpos += dups[pos+rpos+1]
                elseif pos + rpos + 1 > n
                    lpos += dups[pos-lpos-1]
                else
                    dnear = a[pos] - a[pos-lpos-1]
                    dfar = a[pos+rpos+1] - a[pos]
                    tol = max(dnear, dfar) * SQRT_EPS
                    if dnear - dfar > tol
                        rpos += dups[pos+rpos+1]
                    elseif dfar - dnear > tol
                        lpos += dups[pos-lpos-1]
                    else
                        rpos += dups[pos+rpos+1]
                        lpos += dups[pos-lpos-1]
                    end
                end
            end
            lo, hi = pos - lpos, pos + rpos
            for (q, v) in enumerate(vars)
                t = 0.0
                for k in lo:hi
                    t += D[v, k]
                end
                total[q] = t
            end
        end
        J = hi - lo
        f = sqrt(J / (J + 1))
        for (q, v) in enumerate(vars)
            res[q, pos] = f * (D[v, pos] - (total[q] - D[v, pos]) / J)
        end
    end
    return res
end

function residuals(s::Side, n::Int, vars::AbstractVector{Int}, est::Union{Heteroskedastic,Clustered}, F::LPFit,
                   lev::Union{Nothing,LPFit}, kern::RDKernel, d::Int)
    nv = length(vars)
    res = Matrix{Float64}(undef, nv, n)
    k = est isa Clustered ? 0 : est.k                 # clustered residuals are HC0's
    o = F.o
    r = zeros(o + 1)
    @inbounds for i in 1:n
        x = s.u[i] / F.h
        p = 1.0
        for j in 0:o
            r[j+1] = p
            p *= x
        end
        weight = 1.0
        if k == 1
            weight = sqrt(n / (n - d))
        elseif k >= 2
            hii = leverage(s, kern, lev, i)
            weight = k == 2 ? sqrt(1 / (1 - hii)) : 1 / (1 - hii)
        end
        for (q, v) in enumerate(vars)
            pred = 0.0
            for j in 0:o
                pred += F.beta[j+1, q] * r[j+1]
            end
            res[q, i] = weight * (s.D[v, i] - pred)
        end
    end
    return res
end

# The leverage of row i in fit L: w r' G⁻¹ r, zero outside the fit's window.
function leverage(s::Side, kern::RDKernel, L::LPFit, i::Int)
    w = rowweight(s, kern, L.h, i)
    w == 0 && return 0.0
    x = s.u[i] / L.h
    o = L.o
    acc = 0.0
    pa = 1.0
    @inbounds for a in 0:o
        pb = 1.0
        for b in 0:o
            acc += pa * L.invG[a+1, b+1] * pb
            pb *= x
        end
        pa *= x
    end
    return w * acc
end

# The residuals combined as the variance needs them: s' res for each row.
combine(res::Matrix{Float64}, s::AbstractVector{Float64}) = vec(s' * res)

# ----------------------------------------------------------------------------------------
# The meat of the sandwich G⁻¹ M G⁻¹, in the scaled basis

"""
The meat for the scores w r e of a fit at bandwidth h of order o, over rows 1:nres (the rows
the residuals cover; rows outside the window score zero but count in CR1's correction).
"""
function meat(s::Side, kern::RDKernel, h::Float64, o::Int, e::Vector{Float64}, est::RDVariance,
              invG::Matrix{Float64}; k_df::Int = o + 1)
    nres = length(e)
    nh = min(window(s, kern, h), nres)
    k = o + 1
    if !(est isa Clustered)
        q = zeros(2o + 1)
        @inbounds for i in 1:nh
            w = rowweight(s, kern, h, i)
            x = s.u[i] / h
            p = (w * e[i])^2
            for j in 0:2o
                q[j+1] += p
                p *= x
            end
        end
        return hankel(q, o)
    end
    G = s.G
    S = zeros(k, G)                                  # each cluster's score
    Lm = est.k == 1 ? zeros(0, 0) : zeros(2o + 1, G) # each cluster's moments Σ w r^j
    @inbounds for i in 1:nh
        w = rowweight(s, kern, h, i)
        x = s.u[i] / h
        g = s.cl[i]
        p = w * e[i]
        for j in 0:o
            S[j+1, g] += p
            p *= x
        end
        if est.k > 1
            p = w
            for j in 0:2o
                Lm[j+1, g] += p
                p *= x
            end
        end
    end
    if est.k == 1
        present = falses(G)
        for i in 1:nres
            present[s.cl[i]] = true
        end
        ng = count(present)
        return ((nres - 1) / (nres - k_df)) * (ng / (ng - 1)) .* (S * S')
    end
    M = zeros(k, k)
    W = ClusterWork(k)
    C = est.k == 2 ? Matrix(cholesky(Symmetric(invG, :L)).L) : symmetric_inverse(invG)   # C C' = G⁻¹, or G itself
    score = zeros(k)
    @inbounds for g in 1:G
        for b in 1:k, a in 1:k
            W.L[a, b] = Lm[a+b-1, g]
        end
        est.k == 2 ? cr2score!(score, W, S, g, C, k) : cr3score!(score, W, S, g, C, k)
        for b in 1:k, a in 1:k
            M[a, b] += score[a] * score[b]
        end
    end
    return M
end

# ----------------------------------------------------------------------------------------
# The cluster adjustments of CR2 and CR3
#
# Each cluster needs the eigenvalues and eigenvectors of one or two symmetric matrices of the
# fit's order, in every pilot fit of the bandwidth selection as well as in the estimate, and a
# sample may hold hundreds of thousands of clusters. The arithmetic below therefore works in
# arrays made once a call and allocates nothing a cluster.

struct ClusterWork
    L::Matrix{Float64}           # the cluster's moments Σ w r^(a+b)
    A::Matrix{Float64}           # the matrix being decomposed; overwritten
    V::Matrix{Float64}           # its eigenvectors
    B::Matrix{Float64}           # a product
    U::Matrix{Float64}           # the eigenvectors of a second matrix
    λ::Vector{Float64}
    τ::Vector{Float64}
    a::Vector{Float64}
    b::Vector{Float64}
    idx::Vector{Int}
end
ClusterWork(k::Int) = ClusterWork(zeros(k, k), zeros(k, k), zeros(k, k), zeros(k, k), zeros(k, k),
                                  zeros(k), zeros(k), zeros(k), zeros(k), zeros(Int, k))

# The eigenvalues (λ, in no particular order) and eigenvectors (the columns of V) of the
# symmetric matrix in the leading n-by-n block of A, by cyclic Jacobi rotations; A is
# overwritten. For matrices of this size the method needs no workspace and finds the small
# eigenvalues of a positive definite matrix to high relative accuracy.
function jacobi_eigen!(λ::Vector{Float64}, V::Matrix{Float64}, A::Matrix{Float64}, n::Int)
    @inbounds begin
        for j in 1:n, i in 1:n
            V[i, j] = i == j ? 1.0 : 0.0
        end
        for sweep in 1:60
            off = 0.0
            for q in 2:n, p in 1:q-1
                off += abs(A[p, q])
            end
            off == 0 && break
            threshold = sweep < 4 ? 0.2 * off / n^2 : 0.0
            for p in 1:n-1, q in p+1:n
                apq = A[p, q]
                g = 100 * abs(apq)
                if sweep > 4 && abs(A[p, p]) + g == abs(A[p, p]) && abs(A[q, q]) + g == abs(A[q, q])
                    A[p, q] = 0.0; A[q, p] = 0.0                # negligible beside both diagonal elements
                elseif abs(apq) > threshold
                    h = A[q, q] - A[p, p]
                    t = if abs(h) + g == abs(h)
                        apq / h
                    else
                        θ = 0.5 * h / apq
                        (θ < 0 ? -1.0 : 1.0) / (abs(θ) + sqrt(1 + θ^2))
                    end
                    c = 1 / sqrt(1 + t^2); s = t * c
                    A[p, p] -= t * apq; A[q, q] += t * apq
                    A[p, q] = 0.0; A[q, p] = 0.0
                    for r in 1:n
                        (r == p || r == q) && continue
                        arp = A[r, p]; arq = A[r, q]
                        A[r, p] = c * arp - s * arq; A[p, r] = A[r, p]
                        A[r, q] = s * arp + c * arq; A[q, r] = A[r, q]
                    end
                    for r in 1:n
                        vrp = V[r, p]; vrq = V[r, q]
                        V[r, p] = c * vrp - s * vrq
                        V[r, q] = s * vrp + c * vrq
                    end
                end
            end
        end
        for i in 1:n
            λ[i] = A[i, i]
        end
    end
    return nothing
end

# CR2 (Bell and McCaffrey): the score u + L C adj of cluster g, with C C' = G⁻¹ and u the
# column g of S (rdrobust_vce, crv2). adj = E f(Λ) E' C'u from the eigenvalues Λ and
# eigenvectors E of C'LC, with f(λ) = ((1 - λ)^(-1/2) - 1) / λ.
function cr2score!(score::Vector{Float64}, W::ClusterWork, S::Matrix{Float64}, g::Int, C::Matrix{Float64}, k::Int)
    L, A, V, B, λ, a, b = W.L, W.A, W.V, W.B, W.λ, W.a, W.b
    @inbounds begin
        for j in 1:k, i in 1:k                           # B = L C, with C lower triangular
            t = 0.0
            for m in j:k
                t += L[i, m] * C[m, j]
            end
            B[i, j] = t
        end
        for j in 1:k, i in 1:j                           # A = C' B, its upper triangle mirrored
            t = 0.0
            for m in i:k
                t += C[m, i] * B[m, j]
            end
            A[i, j] = t; A[j, i] = t
        end
        jacobi_eigen!(λ, V, A, k)
        for i in 1:k                                     # a = C'u
            t = 0.0
            for m in i:k
                t += C[m, i] * S[m, g]
            end
            a[i] = t
        end
        for i in 1:k                                     # b = f(Λ) E'a
            t = 0.0
            for m in 1:k
                t += V[m, i] * a[m]
            end
            s2 = max(λ[i], 0.0)
            b[i] = s2 < 1e-14 ? 0.0 : t * (1 / sqrt(max(1 - s2, 1e-8)) - 1) / s2
        end
        for i in 1:k                                     # a = E b
            t = 0.0
            for m in 1:k
                t += V[i, m] * b[m]
            end
            a[i] = t
        end
        for i in 1:k                                     # b = C a
            t = 0.0
            for m in 1:i
                t += C[i, m] * a[m]
            end
            b[i] = t
        end
        for i in 1:k
            t = S[i, g]
            for m in 1:k
                t += L[i, m] * b[m]
            end
            score[i] = t
        end
    end
    return score
end

# out = (G - L)⁻¹ u for cluster g, u the column g of U, or zero when G - L is not of full rank
# as Mata's rank() counts it (singular values, here the eigenvalues' sizes, above
# epsilon(1) * rows * the largest).
function cr3solve!(out::Vector{Float64}, W::ClusterWork, U::Matrix{Float64}, g::Int, Gm::Matrix{Float64}, n::Int)
    L, A, V, λ, b = W.L, W.A, W.V, W.λ, W.b
    @inbounds begin
        for j in 1:n, i in j:n                           # the lower triangle, as invsym reads it
            t = Gm[i, j] - L[i, j]
            A[i, j] = t; A[j, i] = t
        end
        jacobi_eigen!(λ, V, A, n)
        largest = 0.0
        for i in 1:n
            largest = max(largest, abs(λ[i]))
        end
        tol = eps(1.0) * n * largest
        full = largest > 0
        for i in 1:n
            full &= abs(λ[i]) > tol
        end
        if !full
            for i in 1:n
                out[i] = 0.0
            end
            return out
        end
        for i in 1:n
            t = 0.0
            for m in 1:n
                t += V[m, i] * U[m, g]
            end
            b[i] = t / λ[i]
        end
        for i in 1:n
            t = 0.0
            for m in 1:n
                t += V[i, m] * b[m]
            end
            out[i] = t
        end
    end
    return out
end

# CR3 (Pustejovsky and Tipton): the score u + L (G - L)⁻¹ u (rdrobust_vce, crv3).
function cr3score!(score::Vector{Float64}, W::ClusterWork, S::Matrix{Float64}, g::Int, Gm::Matrix{Float64}, k::Int)
    x = cr3solve!(W.a, W, S, g, Gm, k)
    @inbounds for i in 1:k
        t = S[i, g]
        for m in 1:k
            t += W.L[i, m] * x[m]
        end
        score[i] = t
    end
    return score
end

"""
The meat of the bias-corrected variance: the scores Q e over rows 1:nres, where row i's Q is
w_h r_h - (h/b)^(p+1) w_b (r_b' G_q⁻¹)[p+2] L, which carries the bias correction
(rdrobust.ado, lines 866 and 1076 to 1083). In the scaled basis of h.
"""
function biasmeat(s::Side, kern::RDKernel, Fp::LPFit, Fq::LPFit, Lv::Vector{Float64}, e::Vector{Float64},
                  est::RDVariance)
    nres = length(e)
    p, q = Fp.o, Fq.o
    h, b = Fp.h, Fq.h
    k = p + 1; kR = q + 1
    chb = (h / b)^(p + 1)
    Q = zeros(k); rb = zeros(kR)
    clustered = est isa Clustered
    G = clustered ? s.G : 0
    qq = clustered && est.k > 1
    M = zeros(k, k)
    S = clustered ? zeros(k, G) : zeros(0, 0)
    P = qq ? zeros(k, kR, G) : zeros(0, 0, 0)
    uq = qq ? zeros(kR, G) : zeros(0, 0)
    Lb = qq ? zeros(2q + 1, G) : zeros(0, 0)
    @inbounds for i in 1:nres
        wh = rowweight(s, kern, h, i); wb = rowweight(s, kern, b, i)
        xh = s.u[i] / h; xb = s.u[i] / b
        pw = 1.0
        for j in 0:q
            rb[j+1] = pw
            pw *= xb
        end
        z = 0.0
        for j in 0:q
            z += rb[j+1] * Fq.invG[j+1, p+2]
        end
        pw = wh
        for j in 0:p
            Q[j+1] = pw - chb * wb * z * Lv[j+1]
            pw *= xh
        end
        ei = e[i]
        if !clustered
            for c in 1:k, a in 1:k
                M[a, c] += ei^2 * Q[a] * Q[c]
            end
        else
            g = s.cl[i]
            for a in 1:k
                S[a, g] += Q[a] * ei
            end
            if qq
                for c in 1:kR, a in 1:k
                    P[a, c, g] += Q[a] * rb[c]
                end
                for c in 1:kR
                    uq[c, g] += rb[c] * wb * ei
                end
                pw = wb
                for j in 0:2q
                    Lb[j+1, g] += pw
                    pw *= xb
                end
            end
        end
    end
    clustered || return M
    if !qq                                          # CR1, with q + 1 in the correction
        present = falses(G)
        for i in 1:nres
            present[s.cl[i]] = true
        end
        ng = count(present)
        return ((nres - 1) / (nres - kR)) * (ng / (ng - 1)) .* (S * S')
    end
    W = ClusterWork(kR)
    Gq = est.k == 3 ? symmetric_inverse(Fq.invG) : Fq.invG      # CR3 needs G_q, CR2 its inverse
    adj = zeros(kR); score = zeros(k)
    @inbounds for g in 1:G
        for c in 1:kR, a in 1:kR
            W.L[a, c] = Lb[a+c-1, g]
        end
        est.k == 2 ? cr2adjust!(adj, W, uq, g, Gq, kR) : cr3solve!(adj, W, uq, g, Gq, kR)
        for a in 1:k
            t = S[a, g]
            for c in 1:kR
                t += P[a, c, g] * adj[c]
            end
            score[a] = t
        end
        for c in 1:k, a in 1:k
            M[a, c] += score[a] * score[c]
        end
    end
    return M
end

# rdrobust_vce_qq_cluster under CR2: out = Λ u for cluster g, u the column g of U, where the
# score is u_Q + P Λ u_q. With L = V Σ² V' on the eigenvalues that are not negligible and
# T = Σ V' G_q⁻¹ V Σ = E τ E', Λ = A ((1 - τ)^(-1/2) - 1) A' and A = V Σ⁻¹ E.
function cr2adjust!(out::Vector{Float64}, W::ClusterWork, U::Matrix{Float64}, g::Int, invGq::Matrix{Float64}, n::Int)
    L, A, V, B, E, σ, τ, a, b, idx = W.L, W.A, W.V, W.B, W.U, W.λ, W.τ, W.a, W.b, W.idx
    @inbounds begin
        for j in 1:n, i in 1:n
            A[i, j] = L[i, j]
        end
        jacobi_eigen!(σ, V, A, n)
        largest = 0.0
        for i in 1:n
            σ[i] = sqrt(max(σ[i], 0.0))
            largest = max(largest, σ[i])
        end
        r = 0
        for i in 1:n
            if σ[i] > largest * 1e-10
                r += 1
                idx[r] = i
            end
        end
        if r == 0
            for i in 1:n
                out[i] = 0.0
            end
            return out
        end
        for c in 1:r, i in 1:n                           # B = G_q⁻¹ V, the kept columns
            t = 0.0
            for m in 1:n
                t += invGq[i, m] * V[m, idx[c]]
            end
            B[i, c] = t
        end
        for c in 1:r, d in 1:r                           # A = Σ V' B Σ
            t = 0.0
            for m in 1:n
                t += V[m, idx[d]] * B[m, c]
            end
            A[d, c] = σ[idx[d]] * σ[idx[c]] * t
        end
        for c in 1:r, d in 1:c-1
            t = 0.5 * (A[d, c] + A[c, d])
            A[d, c] = t; A[c, d] = t
        end
        jacobi_eigen!(τ, E, A, r)
        for d in 1:r                                     # a = Σ⁻¹ V'u
            t = 0.0
            for m in 1:n
                t += V[m, idx[d]] * U[m, g]
            end
            a[d] = t / σ[idx[d]]
        end
        for c in 1:r                                     # b = ((1 - τ)^(-1/2) - 1) E'a
            t = 0.0
            for d in 1:r
                t += E[d, c] * a[d]
            end
            b[c] = t * (1 / sqrt(1 - clamp(τ[c], 0.0, 1 - 1e-10)) - 1)
        end
        for d in 1:r                                     # a = Σ⁻¹ E b
            t = 0.0
            for c in 1:r
                t += E[d, c] * b[c]
            end
            a[d] = t / σ[idx[d]]
        end
        for i in 1:n
            t = 0.0
            for d in 1:r
                t += V[i, idx[d]] * a[d]
            end
            out[i] = t
        end
    end
    return out
end
