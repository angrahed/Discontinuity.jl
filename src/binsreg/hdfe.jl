# Absorbed fixed effects, as binsreg's absorb() estimates them with reghdfe 6.13.1 (Sergio
# Correia; MIT licence), whose rules decide the numbers: observations that are alone in a level
# of any absorbed variable are dropped (repeatedly, until none is), the variables are partialled
# out with the regression weights, regressors left with almost nothing are dropped as collinear
# with the effects, a constant is added back by the regression-through-means formula, and the
# degrees of freedom the effects absorb are counted as reghdfe counts them (levels, less those
# nested in a cluster variable and those made redundant by the other effects).
#
# The partialled-out regressors are held as a matrix: with one absorbed variable each is the
# column less its weighted group means, with several the result of conjugate gradients run to
# rounding error (reghdfe stops at 1e-8, so its numbers carry that error).

# The absorbed variables of a sample: for each, an integer code per row (0 where missing).
struct Absorbed
    codes::Vector{Vector{Int}}
    names::Vector{String}
end
Base.getindex(a::Absorbed, rows) = Absorbed([c[rows] for c in a.codes], a.names)

# Codes 1, 2, ... for the values of a column, 0 for missing values.
absorbcodes(v::AbstractVector) = clustercodes(collect(v))

# reghdfe's fit: `fit.b` and `fit.V` hold the regressors' coefficients and then the constant's,
# with zeros for omitted regressors; `rows` are the rows reghdfe keeps and `resid` their
# residuals, y - xb - d.
struct HDFEFit
    fit::RegFit
    rows::Vector{Int}
    resid::Vector{Float64}
end

# Stata computes two things that hold the constant in the standard error of a derivative, which
# does not depend on it: the band's critical value and the DPI selector's variance. The package
# leaves the constant out; the tests set this to reproduce Stata's numbers.
const STATA_HDFE_CONSTANT = Ref(false)

function hdfe_regress(y::AbstractVector{Float64}, L::LocalDesign, wt::Weights, A::Absorbed;
                      vce::Symbol = :ols, cluster::Union{Nothing,AbstractVector{Int}} = nothing)
    vce in (:hc2, :hc3) && fail("vce = :$vce cannot be combined with absorb(); reghdfe allows :ols, :robust and :cluster")
    vce === :cluster && cluster === nothing && fail("vce = :cluster needs a cluster column")
    wt.kind === :pweight && vce === :ols && (vce = :robust)       # as reghdfe does
    n = nrows(L)
    fw = wt.kind === :fweight

    # The sample: no missing effect (or cluster), then no singleton, repeatedly.
    keep = [all(c[i] > 0 for c in A.codes) && (vce !== :cluster || cluster[i] > 0) for i in 1:n]
    while true
        dropped = false
        for c in A.codes
            counts = zeros(maximum(c; init = 0))
            for i in 1:n
                keep[i] && (counts[c[i]] += fw ? wt.w[i] : 1.0)
            end
            for i in 1:n
                if keep[i] && counts[c[i]] == 1
                    keep[i] = false
                    dropped = true
                end
            end
        end
        dropped || break
    end
    rows = findall(keep)
    isempty(rows) && fail("absorb(): no observations are left once singletons are dropped")
    m = length(rows)
    fe = [recode(c[rows]) for c in A.codes]
    nlev = [maximum(f) for f in fe]
    cl = vce === :cluster ? recode(cluster[rows]) : nothing

    # Weights as reghdfe normalises them: analytic and sampling weights sum to the observations.
    N = fw ? sum(wt.w[rows]) : Float64(m)
    w = !hasweights(wt) ? ones(m) : fw ? wt.w[rows] : wt.w[rows] .* (N / sum(wt.w[rows]))

    # The regressors as a matrix, their weighted means, and the partialled-out data.
    k = ncols(L)
    X = zeros(m, k)
    @inbounds for (t, i) in enumerate(rows), a in 1:L.nb+L.nd
        X[t, colof(L, i, a)] = L.V[a, i]
    end
    yv = Float64.(y[rows])
    sw = sum(w)
    means = (X' * w) ./ sw
    ymean = dot(yv, w) / sw
    norm2 = vec(sum(abs2, X; dims = 1))
    P = Absorber(fe, nlev, w)
    Xt = partial_out!(X, P)                                # in place: X is not needed again
    yt = partial_out!(reshape(yv, :, 1), P)[:, 1]

    # Regressors collinear with the effects: reghdfe's test on unweighted sums of squares.
    ok = [!(sum(abs2, view(Xt, :, j)) / norm2[j] <= 1e-9) for j in 1:k]
    J = findall(ok)
    XJ = length(J) == k ? Xt : Xt[:, J]
    buf = similar(XJ)
    xx = XJ' * (buf .= XJ .* w)
    xy = XJ' * (yt .* w)
    inv_xx, kept = invsym(xx)
    K = findall(kept)
    bJ = zeros(length(J))
    isempty(K) || (bJ[K] = cholesky(Symmetric(xx[K, K])) \ xy[K])
    resid = yt .- XJ * bJ
    mJ = means[J]
    cons = ymean - dot(mJ, bJ)
    Next = fw ? sum(wt.w[rows]) : N
    side = -(mJ' * inv_xx)
    D = [inv_xx side'; side (1 / Next + dot(mJ, inv_xx * mJ))]

    # Degrees of freedom and the variance. reghdfe's meat adds the means back to the
    # partialled-out regressors and a constant, z = (x~ + m, 1); the sums over z z' are
    # expanded so that no copy of the matrix with the means is made.
    df_m = count(kept)
    df_a, nested = absorbed_dof(fe, nlev, cl)
    rss = sum(w .* resid .^ 2)
    function meat(u)
        v = XJ' * u
        su = sum(u)
        Mxx = XJ' * (buf .= XJ .* u) .+ v * mJ' .+ mJ * v' .+ su .* (mJ * mJ')
        Mx1 = v .+ su .* mJ
        return [Mxx Mx1; Mx1' su]
    end
    if vce === :ols
        V = (rss / (N - df_a - df_m)) .* D
    elseif vce === :robust
        u = !hasweights(wt) ? resid .^ 2 : fw ? resid .^ 2 .* w : (resid .* w) .^ 2
        V = D * meat(u) * D .* (N / (N - df_a - df_m))
    else
        v = resid .* w
        nz = size(XJ, 2)
        S = zeros(maximum(cl), nz + 1)
        @inbounds for t in 1:m
            c = cl[t]
            for j in 1:nz
                S[c, j] += v[t] * (XJ[t, j] + mJ[j])
            end
            S[c, nz+1] += v[t]
        end
        G = size(S, 1)
        adj = (N - 1) / (N - (nested > 0) - df_m - df_a) * G / (G - 1)
        V = D * (S' * S) * D .* adj
    end
    V = (V .+ V') ./ 2

    # Back to all regressors and the constant, zeros for the omitted.
    idx = [J; k + 1]
    b = zeros(k + 1)
    b[J] = bJ
    b[k+1] = cons
    Vfull = zeros(k + 1, k + 1)
    Vfull[idx, idx] = V
    return HDFEFit(RegFit(b, Vfull), rows, resid)
end

# Codes 1, 2, ... in ascending order of the given codes.
function recode(c::AbstractVector{Int})
    levels = sort!(unique(c))
    lookup = Dict(l => j for (j, l) in enumerate(levels))
    return [lookup[v] for v in c]
end

# ----------------------------------------------------------------------------------------
# Partialling out
#
# The columns of a matrix less their projection on the absorbed effects, in the inner product
# of the weights. One absorbed variable is one pass of group means. Several are a projection
# on the intersection of their null spaces, which alternating group means (Kaczmarz) reach
# only slowly when the variables are weakly connected: a worker-firm panel in which a tenth of
# the workers move each year takes 1,500 double sweeps. As reghdfe does, the iteration is
# accelerated by conjugate gradients, which reach the same limit in about the square root of
# the steps.
#
# Two variables (the usual case). The one with more levels, A, is removed exactly, and the
# coefficients of the other, B, solve S a = b with S = D_B' W M_A D_B, the Laplacian of the
# graph that joins two levels of B through the levels of A they share. S is applied through
# the distinct pairs of levels, fewer than the rows, and the conjugate gradients are
# preconditioned by the weights of B's levels, which makes them the conjugate gradients of
# reghdfe's symmetric sweep M_A M_B M_A: the quantity they track, r' D^-1 r, bounds the
# squared norm of what one more such sweep would remove.
#
# More than two variables: conjugate gradients on (I - T) y = 0 with the symmetric sweep
# T = M1 M2 ... MG ... M2 M1 over the rows.
#
# Each column runs on its own and stops when that residual is at most HDFE_TOLERANCE of the
# column's norm (after the first variable's means are removed), so a column that has converged
# costs nothing more. The tolerance is at rounding error: the result is within 1e-13 of
# alternating sweeps run until they change nothing, and as close to the exact projection as
# they are. reghdfe stops at 1e-8. The residual is recomputed from the iterate before a column
# is accepted, so rounding in the recurrence cannot pass for convergence, and a round of steps
# that lowers nothing ends the column (with a warning if it is still far from the tolerance).
const HDFE_TOLERANCE = 1e-14
const HDFE_MAXITER = 10_000

# The conjugate-gradient steps taken since the counter was last reset (for the tests).
const HDFE_ITERATIONS = Ref(0)

# The absorbed variables of a fit, ready for partialling out: the codes, the weights, the
# weight of each level and, for two variables, the pairs of levels that share rows, stored by
# level of the variable with more levels (`ptr` delimits each level's pairs, `lev` and `val`
# hold the other variable's level and the pair's weight).
struct Absorber
    fe::Vector{Vector{Int}}             # the variable with the most levels first
    w::Vector{Float64}
    sw::Vector{Vector{Float64}}
    ptr::Vector{Int}
    lev::Vector{Int}
    val::Vector{Float64}
end

function Absorber(fe::Vector{Vector{Int}}, nlev::Vector{Int}, w::Vector{Float64})
    order = sortperm(nlev; rev = true)
    fe, nlev = fe[order], nlev[order]
    sw = [zeros(K) for K in nlev]
    for g in eachindex(fe), t in eachindex(w)
        sw[g][fe[g][t]] += w[t]
    end
    ptr, lev, val = Int[], Int[], Float64[]
    if length(fe) == 2
        fa, fb = fe
        key = [(fa[t] - 1) * nlev[2] + fb[t] for t in eachindex(fa)]
        counts = zeros(Int, nlev[1])
        prev = 0
        for t in sortperm(key)
            if key[t] != prev
                push!(lev, fb[t]); push!(val, w[t])
                counts[fa[t]] += 1
                prev = key[t]
            else
                val[end] += w[t]
            end
        end
        ptr = cumsum([1; counts])
    end
    return Absorber(fe, w, sw, ptr, lev, val)
end

# v less its weighted means within the levels of variable g; `s` is work space.
function demean!(v::AbstractVector{Float64}, P::Absorber, g::Int, s::Vector{Float64})
    f, w, tot = P.fe[g], P.w, P.sw[g]
    fill!(s, 0.0)
    @inbounds for t in eachindex(f)
        s[f[t]] += w[t] * v[t]
    end
    @inbounds for k in eachindex(s)
        s[k] /= tot[k]
    end
    @inbounds for t in eachindex(f)
        v[t] -= s[f[t]]
    end
    return v
end

function wdot(w::Vector{Float64}, a::AbstractVector{Float64}, b::AbstractVector{Float64})
    s = 0.0
    @inbounds @simd for t in eachindex(w)
        s += w[t] * a[t] * b[t]
    end
    return s
end

partial_out!(M::AbstractMatrix{Float64}, fe::Vector{Vector{Int}}, nlev::Vector{Int}, w::Vector{Float64}) =
    partial_out!(M, Absorber(fe, nlev, w))

function partial_out!(M::AbstractMatrix{Float64}, P::Absorber)
    G = length(P.fe)
    work = [zeros(length(s)) for s in P.sw]
    converged = true
    for j in axes(M, 2)
        y = view(M, :, j)
        demean!(y, P, 1, work[1])
        G == 1 && continue
        norm2 = wdot(P.w, y, y)
        norm2 > 0 || continue                     # constant within the first variable's levels
        converged &= G == 2 ? project_two!(y, P, norm2, work[1]) : project_many!(y, P, norm2, work)
    end
    converged || @warn "absorb(): the projection on the fixed effects did not converge"
    return M
end

# Two absorbed variables: y, already free of A's means, less its projection on B's effects
# once A is removed.
function project_two!(y::AbstractVector{Float64}, P::Absorber, norm2::Float64, h::Vector{Float64})
    fa, fb, w = P.fe[1], P.fe[2], P.w
    swa, d = P.sw[1], P.sw[2]
    ptr, lev, val = P.ptr, P.lev, P.val
    K = length(d)
    # q = S p: the weight of each level of B times p, less what the levels of A carry back.
    function laplacian!(q::Vector{Float64}, p::Vector{Float64})
        @inbounds for k in 1:K
            q[k] = d[k] * p[k]
        end
        @inbounds for i in eachindex(swa)
            s = 0.0
            for e in ptr[i]:ptr[i+1]-1
                s += val[e] * p[lev[e]]
            end
            s /= swa[i]
            h[i] = s
            for e in ptr[i]:ptr[i+1]-1
                q[lev[e]] -= val[e] * s
            end
        end
        return q
    end
    b = zeros(K)
    @inbounds for t in eachindex(fb)
        b[fb[t]] += w[t] * y[t]
    end
    a, r, z, p, q = zeros(K), copy(b), zeros(K), zeros(K), zeros(K)
    target = HDFE_TOLERANCE^2 * norm2
    iter, last = 0, Inf
    ok = true
    while true
        # The residual from the coefficients themselves, then up to 200 steps from it.
        if iter > 0
            laplacian!(q, a)
            r .= b .- q
        end
        z .= r ./ d
        rz = dot(r, z)
        # Done, or as far as rounding allows (a round of steps that lowered nothing).
        if rz <= target || rz >= last || iter >= HDFE_MAXITER
            ok = rz <= 1e6 * target
            break
        end
        last = rz
        copyto!(p, z)
        stop = min(iter + 200, HDFE_MAXITER)
        while rz > target && iter < stop
            iter += 1
            laplacian!(q, p)
            pq = dot(p, q)
            pq > 0 || break
            alpha = rz / pq
            @inbounds @simd for k in 1:K
                a[k] += alpha * p[k]
                r[k] -= alpha * q[k]
            end
            z .= r ./ d
            rz_new = dot(r, z)
            beta = rz_new / rz
            rz = rz_new
            @inbounds @simd for k in 1:K
                p[k] = z[k] + beta * p[k]
            end
        end
    end
    HDFE_ITERATIONS[] += iter
    # y less M_A D_B a: B's effect, less its mean within each level of A (left in h).
    laplacian!(q, a)
    @inbounds for t in eachindex(fb)
        y[t] -= a[fb[t]] - h[fa[t]]
    end
    return ok
end

# More than two absorbed variables: conjugate gradients on the symmetric sweep over the rows.
function project_many!(y::AbstractVector{Float64}, P::Absorber, norm2::Float64, work::Vector{Vector{Float64}})
    G, w, m = length(P.fe), P.w, length(P.w)
    # out = T u for u already free of the first variable's means: M1 M2 ... MG ... M2 u.
    function symsweep!(out::Vector{Float64}, u::AbstractVector{Float64})
        copyto!(out, u)
        for g in 2:G
            demean!(out, P, g, work[g])
        end
        for g in G-1:-1:1
            demean!(out, P, g, work[g])
        end
        return out
    end
    r, u, v = zeros(m), zeros(m), zeros(m)
    target = HDFE_TOLERANCE^2 * norm2
    iter, last = 0, Inf
    ok = true
    while true
        symsweep!(v, y)
        @inbounds @simd for t in 1:m
            r[t] = y[t] - v[t]
        end
        ssr = wdot(w, r, r)
        if ssr <= target || ssr >= last || iter >= HDFE_MAXITER
            ok = ssr <= 1e6 * target
            break
        end
        last = ssr
        copyto!(u, r)
        stop = min(iter + 200, HDFE_MAXITER)
        while ssr > target && iter < stop
            iter += 1
            symsweep!(v, u)
            @inbounds @simd for t in 1:m
                v[t] = u[t] - v[t]                  # (I - T) u
            end
            uv = wdot(w, u, v)
            uv > 0 || break
            alpha = ssr / uv
            @inbounds @simd for t in 1:m
                y[t] -= alpha * u[t]
                r[t] -= alpha * v[t]
            end
            ssr_new = wdot(w, r, r)
            beta = ssr_new / ssr
            ssr = ssr_new
            @inbounds @simd for t in 1:m
                u[t] = r[t] + beta * u[t]
            end
        end
    end
    HDFE_ITERATIONS[] += iter
    return ok
end

# reghdfe's estimate_dof() for intercept-only effects with the default dof adjustments
# (pairwise, clusters): each variable absorbs its levels, less all of them when it is nested in
# the cluster variable, less one for every variable after the first (and the first too when one
# is nested), and less the mobility groups each pair leaves. Returns the absorbed degrees of
# freedom and those of nested variables.
function absorbed_dof(fe::Vector{Vector{Int}}, nlev::Vector{Int}, cl)
    G = length(fe)
    M = zeros(Int, G)
    nested = falses(G)
    df_nested = 0
    if cl !== nothing
        for g in 1:G
            if nested_within(fe[g], cl, nlev[g])
                M[g] = nlev[g]
                nested[g] = true
                df_nested += nlev[g]
            end
        end
    end
    rest = findall(!, nested)
    if length(rest) > 1 || (!isempty(rest) && df_nested > 0)
        skip = df_nested == 0
        for g in rest
            skip ? (skip = false) : (M[g] = 1)
        end
    end
    for (a, i) in enumerate(rest), j in rest[a+1:end]
        M[j] = max(M[j], components(fe[i], fe[j], nlev[i], nlev[j]))
    end
    return sum(nlev) - sum(M), df_nested
end

# Whether every level of f lies within one cluster.
function nested_within(f::Vector{Int}, cl::Vector{Int}, K::Int)
    owner = zeros(Int, K)
    for t in eachindex(f)
        o = owner[f[t]]
        o == 0 ? (owner[f[t]] = cl[t]) : (o == cl[t] || return false)
    end
    return true
end

# The connected components of the bipartite graph whose edges are the rows joining a level of f
# to a level of g (reghdfe's mobility groups).
function components(f::Vector{Int}, g::Vector{Int}, Kf::Int, Kg::Int)
    parent = collect(1:Kf+Kg)
    root(x) = (while parent[x] != x; parent[x] = parent[parent[x]]; x = parent[x]; end; x)
    for t in eachindex(f)
        a, b = root(f[t]), root(Kf + g[t])
        a == b || (parent[a] = b)
    end
    return count(x -> root(x) == x, 1:Kf+Kg)
end
