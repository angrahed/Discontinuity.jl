# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata files binsreg.ado,
# binsregselect.ado, binstest.ado and binspwc.ado, which call `regress`. GNU General Public
# License, version 3.
#
# The columns of a regression, row by row: the p + 1 spline columns that are not zero in the
# row's bin (none without a spline), then dense columns (controls, powers of x), then a constant
# if asked, which Stata puts last. Row i's values are V[:, i]; its spline columns start at
# first[i]. Sums over rows then cost (p + 1 + dense columns)^2 a row, whatever the number of
# bins.
struct LocalDesign
    V::Matrix{Float64}
    first::Vector{Int}
    nb::Int                  # spline values a row holds: p + 1, or 0
    ns::Int                  # spline columns in all
    nd::Int                  # dense columns, the constant included
    constant::Bool
end

ncols(L::LocalDesign) = L.ns + L.nd
nrows(L::LocalDesign) = size(L.V, 2)

function LocalDesign(S::Union{Nothing,Spline}, x::AbstractVector{Float64}, xcat::AbstractVector{<:Integer},
                     deriv::Int, D::AbstractMatrix = zeros(length(x), 0); constant::Bool = false)
    n = S === nothing ? size(D, 1) : length(x)
    nb = S === nothing ? 0 : S.p + 1
    nd = size(D, 2) + constant
    V = Matrix{Float64}(undef, nb + nd, n)
    first = zeros(Int, n)
    @inbounds for i in 1:n
        S === nothing || (first[i] = spline!(view(V, 1:nb, i), S, x[i], xcat[i], deriv))
        for j in 1:size(D, 2)
            V[nb+j, i] = D[i, j]
        end
        constant && (V[nb+nd, i] = 1.0)
    end
    return LocalDesign(V, first, nb, S === nothing ? 0 : ncols(S), nd, constant)
end

# The same rows with the spline part only (Stata's X of the fit before the controls).
splinepart(L::LocalDesign) = LocalDesign(L.V[1:L.nb, :], L.first, L.nb, L.ns, 0, false)

# The column of row i's a-th value.
@inline colof(L::LocalDesign, i::Int, a::Int) = a <= L.nb ? L.first[i] + a - 1 : L.ns + a - L.nb

# sum(w_i z_i z_i') over the rows, in the upper triangle of A, with sum(w_i y_i z_i) in r.
function crossprod!(A::Matrix{Float64}, r::Union{Nothing,Vector{Float64}}, L::LocalDesign, w, y, rows)
    m = L.nb + L.nd
    @inbounds for i in rows
        wi = w(i)
        for a in 1:m
            ca = colof(L, i, a)
            va = wi * L.V[a, i]
            r === nothing || (r[ca] += va * y[i])
            for b in 1:m
                cb = colof(L, i, b)
                cb >= ca && (A[ca, cb] += va * L.V[b, i])
            end
        end
    end
    return A
end
symmetrise!(A) = (for j in axes(A, 2), i in j+1:size(A, 1); A[i, j] = A[j, i]; end; A)

# z_i' b and z_i' V z_i for each row.
function predict(L::LocalDesign, b::AbstractVector{Float64})
    out = zeros(nrows(L))
    @inbounds for i in eachindex(out), a in 1:L.nb+L.nd
        out[i] += L.V[a, i] * b[colof(L, i, a)]
    end
    return out
end
function quadform(L::LocalDesign, V::AbstractMatrix{Float64}, i::Int)
    m = L.nb + L.nd
    q = 0.0
    @inbounds for a in 1:m
        ca = colof(L, i, a)
        t = 0.0
        for b in 1:m
            t += V[ca, colof(L, i, b)] * L.V[b, i]
        end
        q += L.V[a, i] * t
    end
    return q
end
predse(L::LocalDesign, V::AbstractMatrix{Float64}) = [sqrt(max(quadform(L, V, i), 0.0)) for i in 1:nrows(L)]

# `regress y X [wt], nocon vce()` (with a constant if the design has one) on a local design.
# Rows whose cluster is missing (code 0) are left out, as `regress, vce(cluster)` leaves them
# out. Columns collinear with earlier ones are omitted, the constant kept first.
function regress(y::AbstractVector{Float64}, L::LocalDesign, wt::Weights; vce::Symbol = :ols,
                 cluster::Union{Nothing,AbstractVector{Int}} = nothing)
    vce === :cluster && cluster === nothing && fail("vce = :cluster needs a cluster column")
    n = nrows(L)
    rows = vce === :cluster && any(==(0), cluster) ? findall(!=(0), cluster) : (1:n)
    k = ncols(L)
    fw = hasweights(wt)
    w(i) = fw ? wt.w[i] : 1.0
    A = zeros(k, k)
    r = zeros(k)
    symmetrise!(crossprod!(A, r, L, w, y, rows))
    order = L.constant ? [k; 1:k-1] : collect(1:k)
    Ainv, kept = invsym(A; order)
    b = zeros(k)
    K = findall(kept)
    isempty(K) || (b[K] = cholesky(Symmetric(A[K, K])) \ r[K])
    fitted = predict(L, b)
    e = zeros(n)
    for i in rows
        e[i] = y[i] - fitted[i]
    end
    rank = count(kept)
    N = wt.kind === :fweight ? sum(w(i) for i in rows) : Float64(length(rows))
    if vce === :ols
        V = (sum(w(i) * e[i]^2 for i in rows) / (N - rank)) .* Ainv
    elseif vce === :robust
        u2 = wt.kind === :fweight ? (i -> w(i) * e[i]^2) : (i -> (w(i) * e[i])^2)
        meat = symmetrise!(crossprod!(zeros(k, k), nothing, L, u2, y, rows))
        V = (N / (N - rank)) .* (Ainv * meat * Ainv)
    elseif vce === :hc2 || vce === :hc3
        # Leverage of one observation; a frequency weight counts copies of it.
        function u2h(i)
            h = quadform(L, Ainv, i)
            u = wt.kind === :fweight ? w(i) * e[i]^2 : (h *= w(i); (w(i) * e[i])^2)
            return vce === :hc2 ? u / (1 - h) : u / (1 - h)^2
        end
        meat = symmetrise!(crossprod!(zeros(k, k), nothing, L, u2h, y, rows))
        V = Ainv * meat * Ainv
    elseif vce === :cluster
        meat, G = clustermeat(L, i -> w(i) * e[i], cluster, rows)
        V = ((N - 1) / (N - rank) * G / (G - 1)) .* (Ainv * meat * Ainv)
    else
        fail("vce = :$vce is not supported")
    end
    V = (V .+ V') ./ 2
    return RegFit(b, V)
end

# sum over clusters of S_g S_g', with S_g = sum of u_i z_i over the cluster's rows, and the
# number of clusters. When each cluster's rows are adjacent (clusters of equal x values, as the
# DPI selector forms them), each S_g touches only the columns of its rows and is summed in
# place; otherwise the scores are stored by cluster.
function clustermeat(L::LocalDesign, u, cluster::AbstractVector{Int}, rows)
    k = ncols(L)
    m = L.nb + L.nd
    meat = zeros(k, k)
    if adjacent(cluster, rows)
        Sg = zeros(k)
        G = 0
        lo, hi = typemax(Int), 0              # the spline columns the cluster touched
        rows_ = collect(rows)
        for (t, i) in enumerate(rows_)
            ui = u(i)
            for a in 1:m
                c = colof(L, i, a)
                Sg[c] += ui * L.V[a, i]
                a <= L.nb && (lo = min(lo, c); hi = max(hi, c))
            end
            if t == length(rows_) || cluster[rows_[t+1]] != cluster[i]
                G += 1
                cols = [lo <= hi ? (lo:hi) : (1:0); L.ns+1:k]
                for a in cols, b in cols
                    meat[a, b] += Sg[a] * Sg[b]
                end
                Sg[cols] .= 0.0
                lo, hi = typemax(Int), 0
            end
        end
        return meat, G
    end
    S = zeros(maximum(cluster), k)
    for i in rows
        ui = u(i)
        @inbounds for a in 1:m
            S[cluster[i], colof(L, i, a)] += ui * L.V[a, i]
        end
    end
    S = S[sort!(unique(cluster[rows])), :]
    return S' * S, size(S, 1)
end

# Whether each cluster's rows are adjacent.
function adjacent(cluster::AbstractVector{Int}, rows)
    seen = falses(maximum(cluster; init = 0))
    prev = 0
    for i in rows
        c = cluster[i]
        if c != prev
            seen[c] && return false
            seen[c] = true
            prev = c
        end
    end
    return true
end

