# Quantile regression on a local design, for binsqreg (binsreg 2.2, Cattaneo, Crump, Farrell and
# Feng). GNU General Public License, version 3.
#
# Stata's binsqreg calls `qreg` and `bsqreg`. qreg finds the coefficients with a simplex method
# (an optimal vertex of the linear programme) and its variance from the density of the errors at
# the quantile, estimated as [R] qreg (Methods and formulas) and qreg.ado describe: iid or robust,
# the density from fitted values at tau -/+ h, from residuals or from a kernel, and the bandwidth
# h of Hall and Sheather, Bofinger or Chamberlain. This file reproduces those numbers.
#
# The coefficients minimise sum w_i rho_tau(y_i - x_i'b) over n rows and k columns, where each
# row of a binscatter design touches only its p + 1 spline columns and the controls. An interior
# point method (Frisch-Newton, Portnoy and Koenker 1997) needs only the k-by-k matrices X'DX,
# summed row by row over the LocalDesign; it ends near the optimal face, from which the k rows
# with the smallest residuals give a vertex, and simplex steps from there reach an optimal
# vertex. Its coefficients solve X_B b = y_B for the k basic rows B, which is the number Stata's
# simplex reports when the solution is unique.

# ----------------------------------------------------------------------------------------
# Rows over the kept columns

# Columns that Stata's _rmcoll keeps: those not collinear with the columns before them, the
# constant kept first (as `regress`). Rows are weighted as qreg weights them. A column is
# collinear when sweeping the columns before it leaves less than 1e-9 of its sum of squares:
# the spline columns sum to the constant, and rounding leaves the last of them up to 3e-13 of
# its own (with sampling weights), more than invsym's 1e-13 tolerance, while the columns of
# binscatter designs keep at least a tenth.
function qr_kept(L::LocalDesign, w)
    k = ncols(L)
    A = symmetrise!(crossprod!(zeros(k, k), nothing, L, w === nothing ? (_ -> 1.0) : (i -> w[i]), Float64[], 1:nrows(L)))
    S = copy(A)
    kept = falses(k)
    col = zeros(k)
    for j in (L.constant ? [k; 1:k-1] : 1:k)
        piv = S[j, j]
        (A[j, j] > 0 && piv > 1e-9 * A[j, j]) || continue
        kept[j] = true
        copyto!(col, view(S, :, j))
        @inbounds for b in 1:k
            cb = col[b]
            cb == 0 && continue
            for a in 1:k
                S[a, b] -= (col[a] * cb) / piv
            end
        end
    end
    return kept
end

# The position of each column among the kept ones, 0 for an omitted column.
function keptpositions(kept::AbstractVector{Bool})
    pos = zeros(Int, length(kept))
    pos[kept] = 1:count(kept)
    return pos
end

# The rows of a local design over the kept columns, as the solver takes them: row t's values in
# X[t, :], in the design's order, and the runs of consecutive rows that share their columns (a
# bin's rows, as binsreg sorts the data by x), with the kept position of each value in the run
# (0 for an omitted column). Sums over the rows are taken run by run, as dot products down the
# columns of X, which the compiler vectorises; a pass costs (p + 1 + controls) multiplications
# a row whatever the number of bins.
struct QRRows
    X::Matrix{Float64}
    cols::Matrix{Int}
    runs::Vector{Int}          # run r is rows runs[r]:runs[r+1]-1
    kk::Int
end

nrows(R::QRRows) = size(R.X, 1)
nruns(R::QRRows) = length(R.runs) - 1

function QRRows(L::LocalDesign, pos::Vector{Int}, kk::Int, rows::AbstractVector{Int} = 1:nrows(L))
    m = L.nb + L.nd
    n = length(rows)
    X = Matrix{Float64}(undef, n, m)
    n == 0 && return QRRows(X, zeros(Int, m, 0), [1], kk)
    runs = [1]
    cols = Int[]
    @inbounds for (t, i) in enumerate(rows)
        for a in 1:m
            X[t, a] = L.V[a, i]
        end
        if t == 1 || (L.nb > 0 && L.first[i] != L.first[rows[t-1]])
            t > 1 && push!(runs, t)
            for a in 1:m
                push!(cols, pos[colof(L, i, a)])
            end
        end
    end
    push!(runs, n + 1)
    return QRRows(X, reshape(cols, m, length(runs) - 1), runs, kk)
end

# out = X b, for b over the kept columns.
function qr_xb!(out::AbstractVector{Float64}, R::QRRows, b::AbstractVector{Float64})
    X = R.X
    @inbounds for r in 1:nruns(R)
        lo, hi = R.runs[r], R.runs[r+1] - 1
        started = false
        for a in axes(X, 2)
            c = R.cols[a, r]
            c == 0 && continue
            ba = b[c]
            if started
                @simd for i in lo:hi
                    out[i] += X[i, a] * ba
                end
            else
                @simd for i in lo:hi
                    out[i] = X[i, a] * ba
                end
                started = true
            end
        end
        if !started
            @simd for i in lo:hi
                out[i] = 0.0
            end
        end
    end
    return out
end

# out = X'v over the kept columns.
function qr_xtv!(out::AbstractVector{Float64}, R::QRRows, v::AbstractVector{Float64})
    fill!(out, 0.0)
    X = R.X
    @inbounds for r in 1:nruns(R)
        lo, hi = R.runs[r], R.runs[r+1] - 1
        for a in axes(X, 2)
            c = R.cols[a, r]
            c == 0 && continue
            s = 0.0
            @simd for i in lo:hi
                s += X[i, a] * v[i]
            end
            out[c] += s
        end
    end
    return out
end

# M = X'DX over the kept columns, d the diagonal of D. Within a run the kept positions rise
# with the columns, so (a, b) with a <= b fills M[ca, cb] with ca <= cb, and its mirror.
function qr_gram!(M::Matrix{Float64}, R::QRRows, d::AbstractVector{Float64})
    fill!(M, 0.0)
    X = R.X
    m = size(X, 2)
    @inbounds for r in 1:nruns(R)
        lo, hi = R.runs[r], R.runs[r+1] - 1
        for b in 1:m
            cb = R.cols[b, r]
            cb == 0 && continue
            for a in 1:b
                ca = R.cols[a, r]
                ca == 0 && continue
                s = 0.0
                @simd for i in lo:hi
                    s += d[i] * X[i, a] * X[i, b]
                end
                M[ca, cb] += s
                ca == cb || (M[cb, ca] += s)
            end
        end
    end
    return M
end

# Row t over the kept columns, as a dense vector.
function qr_row!(v::AbstractVector{Float64}, R::QRRows, t::Int)
    fill!(v, 0.0)
    r = searchsortedlast(R.runs, t)
    @inbounds for a in axes(R.X, 2)
        c = R.cols[a, r]
        c > 0 && (v[c] += R.X[t, a])
    end
    return v
end

# ----------------------------------------------------------------------------------------
# The interior point method

# The linear programme in its dual form: maximise y'a subject to X'a = rhs and 0 <= a <= w,
# solved as min c'a with c = -y by Mehrotra's predictor-corrector method. For the whole problem
# rhs = (1 - tau) X'w, and the start a = (1 - tau) w is feasible; a problem from which rows
# have been set aside has another rhs, and the method closes the gap X'a - rhs as it goes. The
# multipliers of the equality constraints are -b. Returns b over the kept columns. An iteration
# takes three passes over the rows with X and four without; the step lengths' and the
# predictor's centring are summed in those passes. `centred` says that y is already the
# residual of a least-squares fit on these columns (qr_coef's), whose own fit is zero.
function qr_interior(y::AbstractVector{Float64}, R::QRRows, w::AbstractVector{Float64}, rhs::Vector{Float64},
                     tau::Float64; maxit::Int = 80, tol::Float64 = 1e-11, centred::Bool = false)
    n, kk = nrows(R), R.kk
    M = zeros(kk, kk)
    g = zeros(kk)
    rp = zeros(kk)
    # Start: a = (1 - tau) w, and b from weighted least squares.
    x = (1 - tau) .* w
    u = w
    b = centred ? zeros(kk) : qr_solvepd(qr_gram!(M, R, w), qr_xtv!(g, R, w .* y))
    xl = centred ? zeros(n) : qr_xb!(zeros(n), R, b)
    sa = 0.0
    @inbounds for i in 1:n
        sa += abs(y[i] - xl[i])
    end
    # The start's distance from the bounds and the tolerance of the gap are in units of y (its
    # mean absolute residual), so that the iterations do not depend on the scale of y.
    delta = max(sa / n, 1e-8 * maximum(abs, y), floatmin(Float64))
    z, s = similar(x), similar(x)
    @inbounds for i in 1:n
        r = y[i] - xl[i]
        z[i] = max(-r, 0.0) + delta         # z - s = -r: the dual constraints hold at the start
        s[i] = max(r, 0.0) + delta
    end
    lam = .-b
    v, ix, iv, rd, theta, t, dx, dz, ds, rxz, rvs = (similar(x) for _ in 1:11)
    for _ in 1:maxit
        # Residuals of the constraints (A x = rhs, A'lam + z - s = c), the gap and the scaling.
        qr_xb!(xl, R, lam)
        gap, obj = 0.0, 0.0
        @inbounds @simd for i in 1:n
            vi = u[i] - x[i]
            v[i] = vi
            ix[i] = 1 / x[i]
            iv[i] = 1 / vi
            rd[i] = -y[i] - xl[i] - z[i] + s[i]
            gap += x[i] * z[i] + vi * s[i]
            obj -= y[i] * x[i]
            theta[i] = 1 / (z[i] * ix[i] + s[i] * iv[i])
            t[i] = theta[i] * (rd[i] + z[i] - s[i])                 # the predictor's
        end
        gap <= tol * (delta + abs(obj)) && break
        qr_xtv!(rp, R, x)
        @. rp = rhs - rp
        qr_gram!(M, R, theta)
        F = cholesky(Symmetric(M); check = false)
        if !issuccess(F)
            # Near the optimum theta spans many orders of magnitude; a ridge of 1e-12 of the
            # average diagonal keeps the factorisation going (the vertex is found exactly later).
            M[diagind(M)] .+= 1e-12 * tr(M) / kk
            F = cholesky(Symmetric(M); check = false)
            issuccess(F) || break
        end
        # Predictor (affine scaling): dx = theta (X dlam - rd - z + s), dz = -z - z dx / x,
        # ds = -s + s dx / v. The complementarity after steps ap and ad is
        # gap + ad S1 + ap S2 + ap ad S3.
        dlam = F \ (rp .+ qr_xtv!(g, R, t))
        qr_xb!(xl, R, dlam)
        ap, az, as = Inf, Inf, Inf
        S1, S2, S3 = 0.0, 0.0, 0.0
        @inbounds @simd for i in 1:n
            d = theta[i] * (xl[i] - rd[i] - z[i] + s[i])
            dzi = -z[i] - z[i] * d * ix[i]
            dsi = -s[i] + s[i] * d * iv[i]
            dx[i], dz[i], ds[i] = d, dzi, dsi
            ap = min(ap, qr_ratio(x[i], v[i], d))
            az = min(az, ifelse(dzi < 0, -z[i] / dzi, Inf))
            as = min(as, ifelse(dsi < 0, -s[i] / dsi, Inf))
            S1 += x[i] * dzi + v[i] * dsi
            S2 += d * (z[i] - s[i])
            S3 += d * (dzi - dsi)
        end
        ap, ad = min(ap, 1.0), min(az, as, 1.0)
        mu = gap / (2n)
        muaff = gap + ad * S1 + ap * S2 + ap * ad * S3
        sigma = (max(muaff, 0.0) / (2n) / mu)^3
        # Corrector.
        sm = sigma * mu
        @inbounds @simd for i in 1:n
            a1 = sm - x[i] * z[i] - dx[i] * dz[i]
            a2 = sm - v[i] * s[i] + dx[i] * ds[i]
            rxz[i], rvs[i] = a1, a2
            t[i] = theta[i] * (rd[i] - a1 * ix[i] + a2 * iv[i])
        end
        dlam = F \ (rp .+ qr_xtv!(g, R, t))
        qr_xb!(xl, R, dlam)
        ap, az, as = Inf, Inf, Inf
        @inbounds @simd for i in 1:n
            d = theta[i] * (xl[i] - rd[i] + rxz[i] * ix[i] - rvs[i] * iv[i])
            dzi = (rxz[i] - z[i] * d) * ix[i]
            dsi = (rvs[i] + s[i] * d) * iv[i]
            dx[i], dz[i], ds[i] = d, dzi, dsi
            ap = min(ap, qr_ratio(x[i], v[i], d))
            az = min(az, ifelse(dzi < 0, -z[i] / dzi, Inf))
            as = min(as, ifelse(dsi < 0, -s[i] / dsi, Inf))
        end
        ap = min(1.0, 0.99995 * ap)
        ad = min(1.0, 0.99995 * min(az, as))
        @inbounds @simd for i in 1:n
            x[i] += ap * dx[i]
            z[i] += ad * dz[i]
            s[i] += ad * ds[i]
        end
        lam .+= ad .* dlam
    end
    return .-lam
end

# How far x may step along d and stay within [0, x + v]: Inf when d is zero. Without branches,
# so that the loops computing the step lengths vectorise.
@inline qr_ratio(x::Float64, v::Float64, d::Float64) = ifelse(d == 0, Inf, ifelse(d < 0, -x, v) / d)

function qr_solvepd(M::Matrix{Float64}, r::Vector{Float64})
    F = cholesky(Symmetric(M); check = false)
    issuccess(F) && return F \ r
    return pinv(M) * r
end

# ----------------------------------------------------------------------------------------
# The optimal vertex

# The pattern of a perturbation of y that breaks ties between residuals (row i's value is the
# fractional part of i times the golden ratio, centred, so that no two rows share one). The
# simplex steps apply it as an infinitesimal: a residual that is zero takes the sign of its
# first-order change under y + epsilon p, which is the lexicographic rule and cannot cycle. The
# interior point method takes a small finite multiple of it, so that it ends near the vertex
# that rule selects.
qr_perturbation(n::Int) = [mod(i * 0.6180339887498949, 1.0) - 0.5 for i in 1:n]

# k rows with small residuals whose design rows are linearly independent: the rows in order of
# |r|, each kept if Gram-Schmidt leaves a part of it outside the span of those kept before.
# Near the optimal vertex of a problem whose residuals are distinct, the k smallest are its
# basic rows; they are tried first, with one QR factorisation (whose diagonal is what
# Gram-Schmidt leaves of each row), before the rows are taken one by one.
function qr_pickbasis(R::QRRows, r::Vector{Float64})
    kk, n = R.kk, nrows(R)
    ar = abs.(r)
    v = zeros(kk)
    if n >= kk
        cand = partialsortperm(ar, 1:kk)
        A = zeros(kk, kk)
        for (j, i) in enumerate(cand)
            A[:, j] = qr_row!(v, R, i)
        end
        Rm = qr(A).R
        all(j -> abs(Rm[j, j]) > 1e-9 * norm(view(A, :, j)), 1:kk) && return collect(cand)
    end
    Q = zeros(kk, kk)
    B = Int[]
    for i in sortperm(ar)
        qr_row!(v, R, i)
        nv = norm(v)
        nv == 0 && continue
        for _ in 1:2                              # twice is enough (Kahan)
            for j in 1:length(B)
                q = view(Q, :, j)
                v .-= dot(q, v) .* q
            end
        end
        nr = norm(v)
        nr > 1e-9 * nv || continue
        push!(B, i)
        Q[:, length(B)] = v ./ nr
        length(B) == kk && return B
    end
    fail("quantile regression: the design does not have full rank")
end

# Simplex steps from the vertex of the basis B to an optimal vertex. At a vertex b solves
# X_B b = y_B; the multipliers v of the basic rows solve X_B'(w_B v) = -g, g the sum of
# w_i psi(r_i) x_i over the other rows (gfix holds that sum over rows set aside, whose signs are
# taken as known), and the vertex is optimal when every v lies in [tau - 1, tau]. Otherwise
# the basic row whose v is furthest outside leaves its constraint in the direction that lowers
# the objective, and the step goes to the minimum along that edge, where the slope, which rises
# by w_i |x_i'd| at each residual's zero, turns non-negative: that row enters.
#
# Ties are broken as if y were y + epsilon p for an infinitesimal epsilon (p from
# qr_perturbation): a residual within `tiny` of zero counts as zero and takes the sign of
# q_i = p_i - x_i'X_B^-1 p_B, its first-order change, and residuals that reach zero together
# along an edge are crossed in the order of q_i / (x_i'd). The perturbed problem has no ties,
# so no sequence of steps of length zero can return to a basis, whatever the number of rows on
# the fitted plane (a discrete outcome puts thousands there). `tiny[i]` is the caller's bound
# on the rounding error of row i's residual.
#
# Returns a status, the basis, the coefficients over the kept columns and whether the vertex
# is the only solution. The status is :optimal, or says why no optimal vertex was reached:
# :unbounded (rows set aside can leave the rest without a minimum), :singular (the basis lost
# its rank to rounding) or :maxit. Only an :optimal vertex is a minimiser.
function qr_simplex!(B::Vector{Int}, y::AbstractVector{Float64}, R::QRRows, w::AbstractVector{Float64},
                     tau::Float64, gfix::Vector{Float64}, tiny::AbstractVector{Float64},
                     p::AbstractVector{Float64}; maxit::Int = 50 * R.kk + 1000)
    n, kk = nrows(R), R.kk
    XB = zeros(kk, kk)
    v = zeros(kk)
    for (j, i) in enumerate(B)
        XB[j, :] = qr_row!(v, R, i)
    end
    inB = falses(n)
    inB[B] .= true
    r, a, q, c = zeros(n), zeros(n), zeros(n), zeros(n)
    g = zeros(kk)
    e = zeros(kk)
    bkept = zeros(kk)
    zero_, later, group = Tuple{Float64,Int}[], Tuple{Float64,Int}[], Tuple{Float64,Int}[]
    for _ in 1:maxit
        F = lu(XB; check = false)
        issuccess(F) || return :singular, B, bkept, false
        bkept = F \ y[B]
        qr_xb!(r, R, bkept)
        qr_xb!(q, R, F \ p[B])
        # Each row's residual, the first-order change that signs it when it is zero, and its
        # weight times psi.
        @inbounds for i in 1:n
            if inB[i]
                r[i], q[i], c[i] = 0.0, 0.0, 0.0
            else
                r[i] = y[i] - r[i]
                q[i] = p[i] - q[i]
                c[i] = w[i] * (qr_above(r[i], q[i], tiny[i]) ? tau : tau - 1)
            end
        end
        qr_xtv!(g, R, c)
        g .+= gfix
        mult = .-(F' \ g) ./ w[B]
        (all(isfinite, mult) && all(isfinite, bkept)) || return :singular, B, bkept, false
        worst, h = 0.0, 0
        unique = true
        for j in 1:kk
            viol = max(mult[j] - tau, tau - 1 - mult[j])
            viol > -1e-9 && (unique = false)
            if viol > worst + 1e-10
                worst, h = viol, j
            end
        end
        h == 0 && return :optimal, B, bkept, unique
        # Row B[h] leaves: up (its residual turns positive) when its multiplier is above tau.
        up = mult[h] > tau
        fill!(e, 0.0)
        e[h] = up ? -1.0 : 1.0
        d = F \ e
        qr_xb!(a, R, d)
        slope = w[B[h]] * (up ? tau : 1 - tau) - dot(gfix, d)
        amax = 0.0
        @inbounds for i in 1:n
            inB[i] && continue
            slope -= c[i] * a[i]
            amax = max(amax, abs(a[i]))
        end
        # The slope is the violation again, less w_h times it: without descent along the edge
        # the two disagree, which is rounding for a small violation and a basis too close to
        # singular to trust for a large one.
        slope < 0 || return (worst <= 1e-7 ? :optimal : :singular), B, bkept, false
        # The zeros of the residuals along the edge. A row whose x_i'd is rounding error does
        # not move (it could only bring a basis without rank). A residual at zero crosses at
        # once when the step moves it against its sign; the others cross at r_i / (x_i'd).
        anil = 1e-12 * amax
        empty!(zero_)
        empty!(later)
        @inbounds for i in 1:n
            (inB[i] || abs(a[i]) <= anil) && continue
            if abs(r[i]) <= tiny[i]
                qr_above(r[i], q[i], tiny[i]) == (a[i] > 0) && push!(zero_, (q[i] / a[i], i))
            else
                t = r[i] / a[i]
                t > 0 && push!(later, (t, i))
            end
        end
        enter = 0
        sort!(zero_)
        for (_, i) in zero_
            slope += w[i] * abs(a[i])
            if slope >= 0
                enter = i
                break
            end
        end
        if enter == 0 && !isempty(later)
            sort!(later)
            before = slope
            tstar = NaN
            for (t, i) in later
                slope += w[i] * abs(a[i])
                if slope >= 0
                    tstar = t
                    break
                end
            end
            if !isnan(tstar)
                # The rows that reach zero with the one found (within `tiny`) are crossed in the
                # order of their first-order changes; those before them have crossed.
                empty!(group)
                slope = before
                @inbounds for (t, i) in later
                    if abs(r[i] - tstar * a[i]) <= tiny[i]
                        push!(group, (q[i] / a[i], i))
                    elseif t < tstar
                        slope += w[i] * abs(a[i])
                    end
                end
                sort!(group)
                for (_, i) in group
                    slope += w[i] * abs(a[i])
                    if slope >= 0
                        enter = i
                        break
                    end
                end
            end
        end
        enter == 0 && return :unbounded, B, bkept, false
        inB[B[h]] = false
        inB[enter] = true
        B[h] = enter
        XB[h, :] = qr_row!(v, R, enter)
    end
    return :maxit, B, bkept, false
end

# Whether a residual counts as positive: above `tiny`, or within it (a tie) with a positive
# first-order change under the perturbation.
@inline qr_above(r::Float64, q::Float64, tiny::Float64) = r > tiny || (r >= -tiny && q > 0)

# Rows that can be set aside before solving at tau, from the residuals r of a nearby fit
# (another quantile's on the same rows, or this quantile's on the whole sample): within each
# run of at least 20 rows a column, those whose residual ranks below tau - delta (side -1, below
# the fit) or above tau + delta (side 1), where delta = spread sqrt(tau (1 - tau) m / n_run)
# for the run's m columns, a few standard errors of the fit in units of rank. Rows marked 0 stay
# in the problem. This only saves work: the solution is checked against every row set aside.
function qr_sides(R::QRRows, r::AbstractVector{Float64}, tau::Float64, spread::Float64)
    side = zeros(Int8, nrows(R))
    buf = Float64[]
    for run in 1:nruns(R)
        lo, hi = R.runs[run], R.runs[run+1] - 1
        nr = hi - lo + 1
        m = count(>(0), view(R.cols, :, run))
        nr >= 20m || continue
        delta = spread * sqrt(tau * (1 - tau) * m / nr)
        klo = floor(Int, (tau - delta) * nr)
        khi = ceil(Int, (tau + delta) * nr)
        if klo >= 1
            resize!(buf, nr)
            copyto!(buf, view(r, lo:hi))
            q = partialsort!(buf, klo)
            for i in lo:hi
                r[i] < q && (side[i] = -1)
            end
        end
        if khi <= nr - 1
            resize!(buf, nr)
            copyto!(buf, view(r, lo:hi))
            q = partialsort!(buf, khi)
            for i in lo:hi
                r[i] > q && (side[i] = 1)
            end
        end
    end
    return side
end

# ----------------------------------------------------------------------------------------
# The fit

"""
    QRegFit

A quantile regression as Stata's qreg leaves it: coefficients `b` (zero for an omitted column)
and variance `V` over the columns of the design, the rows `basis` that define the vertex, the
minimised sum of weighted deviations `sum_adev`, the sample size `N` (the sum of frequency
weights), the sparsity, bandwidth and kernel bandwidth of the variance, and whether the solution
is unique (`unique`; Stata prints "alternate solutions exist" otherwise).
"""
struct QRegFit
    b::Vector{Float64}
    V::Matrix{Float64}
    kept::BitVector
    basis::Vector{Int}
    sum_adev::Float64
    q::Float64
    N::Float64
    sparsity::Float64
    bwidth::Float64
    kbwidth::Float64
    unique::Bool
end

qr_weights(wt::Weights, n::Int) = hasweights(wt) ? wt.w : ones(n)

qr_objective(r::AbstractVector{Float64}, w::AbstractVector{Float64}, tau::Float64) =
    sum(w[i] * r[i] * (r[i] < 0 ? tau - 1 : tau) for i in eachindex(r))

# The coefficients of the tau-th quantile regression of y on the design (an optimal vertex),
# over all columns (zeros at omitted ones), the basis rows and whether the vertex is the only
# solution.
#
# The search runs on the residuals u of the weighted least-squares fit, which have the same
# solution less that fit: quantile regression of y - Xc on X gives the coefficients less c. Its
# tolerances are then in units of u's mean absolute value, so the answer does not depend on
# the scale of y, and a level of y far above its spread costs no more digits than the level
# itself takes. A residual counts as zero within `tiny`: 1e-11 of that scale (the rounding of
# the basis solves) plus the rounding error u inherits from y. The interior point method
# starts the search, on u perturbed by 1e-9 of its scale so that it ends near the vertex the
# simplex's tie-breaking rule selects; the k rows it leaves nearest the fit give a vertex and
# the simplex steps go on to an optimal one. The coefficients solve X_B b = y_B on y itself.
#
# A quantile fit does not move when a point far above it moves further up, and neither may the
# search. Rows whose y lies outside fences far beyond the bulk of y (qr_fences) are held at the
# fences for the least-squares fit (which they would drag, and the rows near them would lose to
# rounding the digits it took), are left out of the scale and of the level of y, and bring
# their own rounding error to their tolerance; the interior point method sees u held within
# 1e6 of the scale. The simplex steps run on u itself. Without such rows, the usual case,
# none of this changes anything.
#
# With `pilot`, the residuals of a nearby fit, rows far from it are set aside (qr_sides) and
# the problem is solved on the rest; set-aside rows whose residual turns out to have the other
# sign, or none, are put back and the steps go on, so the vertex is always the whole problem's.
# A problem on the rest that has no optimal vertex (the rows set aside were needed to bound
# it) is solved again on every row. A whole problem whose steps do not reach an optimal vertex
# is an error: no caller is handed a vertex that is not a minimiser. The pilot must be y less
# a fit on these columns (another quantile's residuals, or this quantile's on the whole
# sample): it is also the outcome the search runs on, in place of the least-squares residuals.
const QR_DEBUG = Ref(false)
function qr_coef(y::AbstractVector{Float64}, L::LocalDesign, w::Vector{Float64}, tau::Float64,
                 kept::AbstractVector{Bool}; pilot = nothing, spread::Float64 = 3.0)
    pos = keptpositions(kept)
    kk = count(kept)
    n = length(y)
    kk == 0 && return zeros(ncols(L)), Int[], true
    n < kk && fail("quantile regression: fewer observations than coefficients")
    Rall = QRRows(L, pos, kk)
    lo, hi = qr_fences(y)
    inside = Bool[lo <= v <= hi for v in y]
    bulk = all(inside)
    yc = bulk ? y : clamp.(y, lo, hi)
    u = pilot === nothing ?
        y .- qr_xb!(zeros(n), Rall, qr_solvepd(qr_gram!(zeros(kk, kk), Rall, w), qr_xtv!(zeros(kk), Rall, w .* yc))) : pilot
    sw, su, level = 0.0, 0.0, 0.0
    @inbounds for i in 1:n
        inside[i] || continue
        sw += w[i]
        su += w[i] * abs(u[i])
        level = max(level, abs(y[i]))
    end
    scale = su / sw
    noise = 256 * eps() * level
    # A broadcast, not a comprehension: a closure that captured `level`, which the loop above
    # assigns, would box it, and every row of that loop would then read and write the box.
    tiny = (1e-11 * scale) .+ (256 * eps()) .* max.(level, abs.(y))
    flat = scale <= noise                       # y lies on a plane of the design, to rounding
    p = qr_perturbation(n)
    ue = flat ? u : (bulk ? u : clamp.(u, -1e6 * scale, 1e6 * scale)) .+ (1e-9 * scale) .* p
    side = pilot === nothing ? zeros(Int8, n) : qr_sides(Rall, pilot, tau, spread)
    Xw = qr_xtv!(zeros(kk), Rall, w)
    B = Int[]                                   # the basis, as rows of the sample
    q = zeros(n)
    for round in 1:6
        free = findall(iszero, side)
        nf = length(free)
        R = nf == n ? Rall : QRRows(L, pos, kk, free)
        # X'w over the rows set aside above the fit and below it.
        @inbounds for i in 1:n
            q[i] = side[i] == 1 ? w[i] : 0.0
        end
        Xa = qr_xtv!(zeros(kk), Rall, q)
        @inbounds for i in 1:n
            q[i] = side[i] == -1 ? w[i] : 0.0
        end
        Xbel = qr_xtv!(zeros(kk), Rall, q)
        gfix = tau .* Xa .+ (tau - 1) .* Xbel
        wf, uf, uef, pf, tinyf = w[free], u[free], ue[free], p[free], tiny[free]
        Bf = isempty(B) ? qr_startbasis(uef, R, wf, (1 - tau) .* Xw .- Xa, tau, flat) :
                          [searchsortedfirst(free, i) for i in B]
        status, bk, unique = :rank, zeros(kk), false
        isempty(Bf) || ((status, Bf, bk, unique) = qr_simplex!(Bf, uf, R, wf, tau, gfix, tinyf, pf))
        if status !== :optimal
            nf == n && fail(status === :rank ? "quantile regression: the design does not have full rank" :
                            "quantile regression: the simplex steps did not reach an optimal vertex ($status)")
            QR_DEBUG[] && println("round $round: no optimal vertex without the rows set aside ($status)")
            fill!(side, 0)
            empty!(B)
            continue
        end
        B = free[Bf]
        bad = Int[]
        if nf < n
            r = u .- qr_xb!(zeros(n), Rall, bk)
            for i in 1:n
                sd = side[i]
                sd != 0 && !(sd * r[i] > tiny[i]) && push!(bad, i)
            end
        end
        if isempty(bad)
            XB = zeros(kk, kk)
            v = zeros(kk)
            for (j, i) in enumerate(B)
                XB[j, :] = qr_row!(v, Rall, i)
            end
            b = zeros(ncols(L))
            b[kept] = XB \ y[B]
            return b, sort(B), unique
        end
        # Put back the rows on the wrong side. After many of them, or a third round, the
        # interior point method starts again, on the whole problem after the fifth.
        QR_DEBUG[] && println("round $round: $(length(bad)) rows put back of $(n - nf) set aside")
        side[bad] .= 0
        (length(bad) > 0.05 * nf || round >= 3) && empty!(B)
        round >= 5 && fill!(side, 0)
    end
    error("quantile regression: unreachable")
end

# The basis the simplex steps start from: the k rows the interior point method leaves nearest
# the fit (of any k independent rows when y lies on a plane of the design), as rows of R; none
# when R's rows do not span its columns, which rows set aside can cause.
function qr_startbasis(ye::Vector{Float64}, R::QRRows, w::Vector{Float64}, rhs::Vector{Float64}, tau::Float64,
                       flat::Bool)
    nrows(R) >= R.kk || return Int[]
    r = flat ? ye : ye .- qr_xb!(zeros(nrows(R)), R, qr_interior(ye, R, w, rhs, tau; centred = true))
    try
        return qr_pickbasis(R, r)
    catch e
        e isa DiscontinuityError || rethrow()
        return Int[]
    end
end

# Fences 1e4 interquartile ranges beyond the quartiles of y (the 1st and 99th percentiles when
# the quartiles coincide); no fences when those coincide too. A value outside them is beyond
# any fit the bulk of y allows. A median scale would not do: most residuals of a discrete
# outcome are zero.
function qr_fences(y::AbstractVector{Float64})
    n = length(y)
    n < 4 && return -Inf, Inf
    s = copy(y)
    q1, q3 = partialsort!(s, (n + 3) ÷ 4), partialsort!(s, (3n + 1) ÷ 4)
    if q3 == q1
        q1, q3 = partialsort!(s, max(1, ceil(Int, 0.01n))), partialsort!(s, min(n, floor(Int, 0.99n) + 1))
    end
    (isfinite(q1) && isfinite(q3) && q3 > q1) || return -Inf, Inf
    return q1 - 1e4 * (q3 - q1), q3 + 1e4 * (q3 - q1)
end

# The sample size the bandwidth takes: the sum of frequency weights, else the rows (qreg treats
# sampling weights as importance weights and counts the rows).
qr_nobs(wt::Weights, n::Int) = wt.kind === :fweight ? sum(wt.w) : Float64(n)

# _qreg_bwidth: Hall and Sheather's, Bofinger's or Chamberlain's bandwidth.
function qr_bandwidth(n::Real, tau::Float64, method::Symbol, alpha::Float64)
    invtau = norminvcdf(tau)
    if method === :hsheather
        z = norminvcdf(1 - alpha / 2)
        return n^(-1 / 3) * z^(2 / 3) * (1.5 * normpdf(invtau)^2 / (2 * invtau^2 + 1))^(1 / 3)
    elseif method === :bofinger
        return n^(-1 / 5) * ((4.5 * normpdf(invtau)^4) / (2 * invtau^2 + 1)^2)^(1 / 5)
    end
    z = norminvcdf(1 - alpha / 2)
    return z * sqrt(n^(-1) * tau * (1 - tau))
end

# _qreg_kernel: the kernels of qreg's vce(, kernel()), at u = residual / bandwidth.
function qr_kernel(kernel::Symbol, u::Float64)
    a = abs(u)
    kernel === :epanechnikov && return a < sqrt(5) ? (3 / 4) * (1 - 0.2 * u^2) / sqrt(5) : 0.0
    kernel === :epan2 && return a < 1 ? (3 / 4) * (1 - u^2) : 0.0
    kernel === :biweight && return a < 1 ? (15 / 16) * (1 - u^2)^2 : 0.0
    kernel === :cosine && return a < 0.5 ? 1 + cos(2 * pi * u) : 0.0
    kernel === :gaussian && return normpdf(u)
    kernel === :parzen && return a <= 0.5 ? 4 / 3 - 8 * u^2 + 8 * a^3 : a <= 1 ? (8 / 3) * (1 - a)^3 : 0.0
    kernel === :rectangle && return a < 1 ? 0.5 : 0.0
    return a < 1 ? 1 - a : 0.0                                   # triangle
end

const QR_KERNELS = (:epanechnikov, :epan2, :biweight, :cosine, :gaussian, :parzen, :rectangle, :triangle)

function qr_kernelname(k)
    s = Symbol(lowercase(String(k)))
    s in (:epan, :ep) && return :epanechnikov
    s in (:bi, :biw) && return :biweight
    s in (:cos,) && return :cosine
    s in (:gau, :gauss, :normal) && return :gaussian
    s in (:par,) && return :parzen
    s in (:rec, :rect, :uniform) && return :rectangle
    s in (:tri, :triangular) && return :triangle
    s in QR_KERNELS && return s
    fail("kernel = :$k is not one of $(join(":" .* String.(QR_KERNELS), ", "))")
end

function qr_bwidthname(b)
    s = Symbol(lowercase(String(b)))
    s in (:hsheather, :hs) && return :hsheather
    s in (:bofinger, :bo) && return :bofinger
    s in (:chamberlain, :ch) && return :chamberlain
    fail("bwidth = :$b is not one of :hsheather, :bofinger and :chamberlain")
end

function qr_denmethod(m)
    s = Symbol(lowercase(String(m)))
    s in (:fitted, :fit) && return :fitted
    s in (:residual, :residuals, :res) && return :residual
    s in (:kernel, :ker) && return :kernel
    fail("denmethod = :$m is not one of :fitted, :residual and :kernel")
end

# The p-th percentile of v with weights ws (nothing for none), by Stata's definition.
function qr_pctile(v::AbstractVector{Float64}, ws, p::Float64)
    o = sortperm(v)
    W = ws === nothing ? Float64(length(v)) : sum(ws)
    return cumpctile(v[o], ws === nothing ? nothing : ws[o], W * p / 100)
end

# The mean and standard deviation of `summarize` with frequency or importance weights.
function qr_meansd(v::AbstractVector{Float64}, ws)
    W = ws === nothing ? Float64(length(v)) : sum(ws)
    wsum(f) = ws === nothing ? sum(f(i) for i in eachindex(v)) : sum(ws[i] * f(i) for i in eachindex(v))
    m = wsum(i -> v[i]) / W
    return m, sqrt(wsum(i -> (v[i] - m)^2) / (W - 1))
end

"""
    qreg_fit(y, L, wt, tau; vce = :iid, denmethod = :fitted, kernel = :epanechnikov,
             bwidth = :hsheather, level = 95)

Stata's `qreg y X [wt], quantile(tau) vce(vce, denmethod bwidth)` on the local design `L` (whose
constant, if it has one, is the last column). `wt` holds no weights, frequency weights or
sampling weights (which qreg treats as importance weights). With `vce = :bootstrap` the variance
is bsqreg's, from `reps` samples drawn with `rng`.
"""
function qreg_fit(y::AbstractVector{Float64}, L::LocalDesign, wt::Weights, tau::Float64;
                  vce::Symbol = :iid, denmethod::Symbol = :fitted, kernel::Symbol = :epanechnikov,
                  bwidth::Symbol = :hsheather, level::Real = 95, kept = nothing, reps::Integer = 20,
                  rng::AbstractRNG = Random.default_rng())
    n = length(y)
    n <= 2 && fail("insufficient observations")
    0 < tau < 1 || fail("quantile($tau) is out of range")
    vce in (:iid, :robust, :bootstrap) || fail("vce = :$vce is not one of :iid, :robust and :bootstrap")
    (vce === :robust && denmethod === :residual) && fail("vce(robust, residual) is invalid")
    (vce === :iid && wt.kind === :pweight) && fail("vce(iid) is not possible with pweighted data; pweights imply robust")
    (vce === :bootstrap && hasweights(wt)) && fail("Weights not allowed for bootstrapping.")
    wt.kind === :aweight && fail("qreg does not take analytic weights")
    tau = macro_number(tau)
    w = qr_weights(wt, n)
    kept = kept === nothing ? qr_kept(L, hasweights(wt) ? w : nothing) : kept
    b, basis, unique = qr_coef(y, L, w, tau, kept)
    r = y .- predict(L, b)
    sum_adev = qr_objective(r, w, tau)
    N = qr_nobs(wt, n)
    if vce === :bootstrap
        V = qr_bootstrap(y, L, tau, kept, Int(reps), rng, r)
        return QRegFit(b, V, BitVector(kept), basis, sum_adev, tau, N, NaN, NaN, NaN, unique)
    end
    V, s, band, kband = qr_variance(y, L, wt, w, tau, b, r, basis, kept; vce, denmethod, kernel, bwidth, level)
    return QRegFit(b, V, BitVector(kept), basis, sum_adev, tau, N, s, band, kband, unique)
end

# GetVCE of qreg.ado: the variance from the estimated sparsity (iid) or the matrix of
# densities (robust), and the sparsity, bandwidths and sample size it used.
function qr_variance(y, L::LocalDesign, wt::Weights, w::Vector{Float64}, tau::Float64, b, r, basis, kept;
                     vce::Symbol, denmethod::Symbol, kernel::Symbol, bwidth::Symbol, level::Real)
    n = length(y)
    k = ncols(L)
    alpha = macro_number(1 - level / 100)
    # J = sum of w x x' (w^2 for sampling weights), over the kept columns.
    w2 = wt.kind === :pweight ? w .^ 2 : w
    gram(d) = (A = symmetrise!(crossprod!(zeros(k, k), nothing, L, i -> d[i], Float64[], 1:n));
               A[.!kept, :] .= 0.0; A[:, .!kept] .= 0.0; A)
    J = gram(w2)
    N = qr_nobs(wt, n)
    s, kband, H = NaN, NaN, nothing
    if denmethod === :fitted
        band = qr_bandwidth(N, tau, bwidth, alpha)
        tl, tu = tau - band, tau + band
        (tl <= 0 || tu >= 1) && fail("VCE computation failed; try a different bandwidth or bsqreg")
        # The fit at tau is a pilot for those at tau -/+ h: rows far from it are set aside.
        bl = qr_coef(y, L, w, macro_number(tl), kept; pilot = r)[1]
        bu = qr_coef(y, L, w, macro_number(tu), kept; pilot = r)[1]
        xbl, xbu = predict(L, bl), predict(L, bu)
        if vce === :robust
            # Broadcasts, not a comprehension: a closure that captured `band`, which three branches
            # assign, would box it.
            gaps = xbu .- xbl
            f = ifelse.(gaps .> sqrt(eps()), 2band ./ gaps, 0.0)
            H = invsym(gram(w .* f))[1]
        else
            s = (sum(w .* xbu) - sum(w .* xbl)) / sum(w) / (2band)
        end
    elseif denmethod === :residual
        wr = copy(w)
        use = trues(n)
        for i in basis
            if wt.kind === :fweight
                wr[i] -= 1
                wr[i] == 0 && (use[i] = false)
            else
                use[i] = false
            end
        end
        N = wt.kind === :fweight ? sum(wr[use]) : Float64(count(use))
        N == 0 && fail("no observations remain after dropping residuals associated with the linear programming basis")
        band = qr_bandwidth(N, tau, bwidth, alpha)
        tl, tu = tau - band, tau + band
        (tl < 0 || tu > 1) && fail("VCE computation failed; try a different bandwidth or bsqreg")
        ru = r[use]
        ws = hasweights(wt) ? wr[use] : nothing
        Fl = qr_pctile(ru, ws, macro_number(100 * tl))
        Fu = qr_pctile(ru, ws, macro_number(100 * tu))
        s = (Fu - Fl) / (2band)
        s < eps() && fail("sparsity estimate of $s is too small; computation of coefficient standard errors cannot be completed")
    else
        ws = hasweights(wt) ? w : nothing
        irq = qr_pctile(r, ws, 75.0) - qr_pctile(r, ws, 25.0)
        sd = qr_meansd(r, ws)[2]
        band = qr_bandwidth(N, tau, bwidth, alpha)
        sr = irq / 1.34
        kk = sd < sr ? sd : sr
        (tau - band <= 0 || tau + band >= 1) && fail("VCE computation failed; try a different bandwidth or bsqreg")
        kband = kk * (norminvcdf(tau + band) - norminvcdf(tau - band))
        kv = qr_kernel.(kernel, r ./ kband)
        if vce === :robust
            H = invsym(gram(w .* kv) ./ kband)[1]
        else
            s = kband / (sum(w .* kv) / sum(w))
        end
    end
    if vce === :iid
        V = (tau * (1 - tau) * s^2) .* invsym(J)[1]
    else
        V = (tau * (1 - tau)) .* (H * J * H)
    end
    return (V .+ V') ./ 2, s, band, kband
end

# bsqreg: the variance of the coefficients over `reps` bootstrap samples (rows drawn with
# replacement, each fit by qreg), with the divisor reps - 1. A sample in which a column is
# collinear that is not in the full sample is drawn again, as bsqreg does. The residuals r of
# the fit on the whole sample are each sample's pilot.
function qr_bootstrap(y::AbstractVector{Float64}, L::LocalDesign, tau::Float64, kept::AbstractVector{Bool},
                      reps::Int, rng::AbstractRNG, r::AbstractVector{Float64})
    reps < 2 && fail("reps($reps) must be greater than 1")
    n = length(y)
    k = ncols(L)
    draws = zeros(k, reps)
    j = 0
    attempts = 0
    while j < reps
        attempts += 1
        attempts > 100reps && fail("bootstrap samples keep dropping columns")
        cnt = zeros(n)
        for _ in 1:n
            cnt[rand(rng, 1:n)] += 1
        end
        rows = findall(>(0), cnt)
        sub = LocalDesign(L.V[:, rows], L.first[rows], L.nb, L.ns, L.nd, L.constant)
        qr_kept(sub, cnt[rows]) == kept || continue
        j += 1
        draws[:, j] = qr_coef(y[rows], sub, cnt[rows], macro_number(tau), kept; pilot = r[rows], spread = 4.5)[1]
    end
    m = sum(draws; dims = 2) ./ reps
    D = draws .- m
    return (D * D') ./ (reps - 1)
end
