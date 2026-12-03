# The polynomial bases of the density fits, and the solution of a fit from its sums. Each fit
# regresses the empirical distribution function on a polynomial in the distance from the
# evaluation point, scaled by the bandwidth. Stata uses the powers 1, t, t^2, ... and inverts
# their Gram matrix, whose condition number passes 1e13 at order 9 (rdbwdensity's bias fit at
# p = 7) and leaves a few correct digits.
#
# Here the basis is a family of Jacobi polynomials, orthogonal under a weight like the
# kernel's, on the interval the rows of the fit occupy: the smallest interval that holds the
# evaluation point and every row within the bandwidth. A bandwidth can reach far beyond the
# data (a pilot bandwidth is set by the longer side of a skewed running variable, and a user
# may give any), and polynomials orthogonal on the bandwidth's interval are then nearly
# collinear on the part of it the rows fill: with the rows in the first thirtieth of the
# interval the Gram matrix of an order-4 fit has a condition number of 1e15. On the rows' own
# interval it stays small whatever the bandwidth. The coefficients the estimates need (the
# coefficient of the k-th power of the distance) are read off with the derivatives of the
# polynomials at the evaluation point.

# A family of Jacobi polynomials P_n^(a,b), orthogonal on [-1, 1] under (1 - u)^a (1 + u)^b.
struct Jacobi
    a::Int
    b::Int
end

const MAXTERMS = 20          # rdbwdensity's bias fit at p = 7 has 10 terms, lpbwdensity's 11; q may be larger

# The families: on one side of a point, orthogonal under the triangular weight (also used for
# the Epanechnikov kernel, which it bounds within a factor of two) or under the uniform weight;
# on both sides, under (1 - u^2) or the uniform weight.
onesided(k::RDKernel) = k isa Uniform ? Jacobi(0, 0) : Jacobi(1, 0)
twosided(k::RDKernel) = k isa Uniform ? Jacobi(0, 0) : Jacobi(1, 1)

# 2n(n+a+b)(2n+a+b-2) P_n = (2n+a+b-1)((2n+a+b)(2n+a+b-2) u + a^2 - b^2) P_{n-1}
#                           - 2(n+a-1)(n+b-1)(2n+a+b) P_{n-2}, as (c1, c2, c3, c4): c1 P_n = (c2 + c3 u) P_{n-1} - c4 P_{n-2}.
@inline function jacobi_recurrence(n::Int, a::Int, b::Int)
    s = 2n + a + b
    return (2n * (n + a + b) * (s - 2), (s - 1) * (a^2 - b^2), (s - 1) * s * (s - 2), 2 * (n + a - 1) * (n + b - 1) * s)
end

# The first K polynomials of the family (a, b) at u, written into φ.
@inline function jacobi!(φ::Vector{Float64}, a::Int, b::Int, u::Float64, K::Int)
    @inbounds begin
        φ[1] = 1.0
        K == 1 && return φ
        φ[2] = (a + 1) + (a + b + 2) * (u - 1) / 2
        for n in 2:K-1
            c1, c2, c3, c4 = jacobi_recurrence(n, a, b)
            φ[n+1] = ((c2 + c3 * u) * φ[n] - c4 * φ[n-1]) / c1
        end
    end
    return φ
end

# The basis of one fit: the polynomials of a family in u = (z - mid) / half, where z is the
# fit's variable (a distance from the evaluation point in bandwidths, zero at the point) and
# [mid - half, mid + half] is the interval of the fit.
struct Basis
    a::Int
    b::Int
    mid::Float64
    half::Float64
end

# The basis on [lo, hi], an interval that holds zero. An interval of no length (every row at
# the evaluation point) can only carry a constant, whatever its scale.
function Basis(J::Jacobi, lo::Float64, hi::Float64)
    half = (hi - lo) / 2
    return half > 0 ? Basis(J.a, J.b, (hi + lo) / 2, half) : Basis(J.a, J.b, 0.0, 1.0)
end

@inline basis!(φ::Vector{Float64}, B::Basis, z::Float64, K::Int) = jacobi!(φ, B.a, B.b, (z - B.mid) / B.half, K)

# The functional that reads the coefficient of z^k off the coefficients of the first K
# polynomials: their k-th derivatives at z = 0 over k!, from
# d^k/du^k P_n^(a,b) = (n + a + b + 1) ... (n + a + b + k) / 2^k P_{n-k}^(a+k,b+k).
function taylor(B::Basis, K::Int, k::Int)
    K <= MAXTERMS || fail("a local polynomial of order $(K - 1) is above the highest supported, $(MAXTERMS - 1)")
    out = zeros(K)
    k < K || return out
    φ = jacobi!(zeros(K - k), B.a + k, B.b + k, -B.mid / B.half, K - k)
    for n in k:K-1
        c = 1.0
        for i in 1:k
            c *= (n + B.a + B.b + i) / (2 * i * B.half)
        end
        out[n+1] = c * φ[n-k+1]
    end
    return out
end

# ----------------------------------------------------------------------------------------
# The sums of a fit and their solution
#
# A fit's rows are fed to an accumulator, each as a basis row φ, its weight w and its weighted
# responses wy (one per right-hand side). The first accumulator sums the Gram matrix and is
# solved by a Cholesky factorisation. That squares the condition number of the rows, which the
# basis keeps small for data that fill their interval; where it does not (a pivot of the factor
# under 1e-4 of its column's norm: most of the weight in a small part of the interval, or a
# value at the edge of the bandwidth with almost no weight), the rows are fed again to the
# second accumulator, which rotates each row into a triangular factor and does not square
# anything. A pivot of that factor under 1e-10 of its column's norm means the rows do not
# determine the coefficients, and the fit has no solution.

const GRAM_PIVOT = 1e-4
const ROTATION_PIVOT = 1e-10

struct GramSums
    G::Matrix{Float64}          # the lower triangle of sum(w φ φ')
    rhs::Matrix{Float64}        # sum(wy φ), a column per response
end
GramSums(K::Int, M::Int) = GramSums(zeros(K, K), zeros(K, M))

@inline function add!(s::GramSums, φ::Vector{Float64}, K::Int, w::Float64, wy::NTuple{M,Float64}) where {M}
    G, rhs = s.G, s.rhs
    @inbounds for j in 1:K
        fj = w * φ[j]
        for m in 1:M
            rhs[j, m] += wy[m] * φ[j]
        end
        for i in j:K
            G[i, j] += fj * φ[i]
        end
    end
    return nothing
end

struct Rotations
    R::Matrix{Float64}          # the upper triangular factor of the rows fed so far
    z::Matrix{Float64}          # the right-hand sides, rotated with them
    row::Vector{Float64}
    y::Vector{Float64}
end
Rotations(K::Int, M::Int) = Rotations(zeros(K, K), zeros(K, M), zeros(K), zeros(M))

# The row sqrt(w) φ with responses wy / sqrt(w), rotated into the factor column by column.
function add!(s::Rotations, φ::Vector{Float64}, K::Int, w::Float64, wy::NTuple{M,Float64}) where {M}
    w > 0 || return nothing
    R, z, row, y = s.R, s.z, s.row, s.y
    root = sqrt(w)
    @inbounds begin
        for k in 1:K
            row[k] = root * φ[k]
        end
        for m in 1:M
            y[m] = wy[m] / root
        end
        for k in 1:K
            x = row[k]
            x == 0 && continue
            r = hypot(R[k, k], x)
            c, d = R[k, k] / r, x / r
            R[k, k] = r
            for j in k+1:K
                t, u = R[k, j], row[j]
                R[k, j] = c * t + d * u
                row[j] = c * u - d * t
            end
            for m in 1:M
                t, u = z[k, m], y[m]
                z[k, m] = c * t + d * u
                y[m] = c * u - d * t
            end
        end
    end
    return nothing
end

# A solved fit: the upper triangular factor R of the Gram matrix G = R'R and the coefficients,
# a column per response.
struct Solution
    R::Matrix{Float64}
    coef::Matrix{Float64}
end

# inv(G) a, for a functional a of the coefficients.
functional(s::Solution, a::Vector{Float64}) = (R = UpperTriangular(s.R); R \ (R' \ a))

# The solution from the Gram matrix, or `nothing` when a pivot of its Cholesky factor is too
# small for the squared conditioning to be trusted.
function solution(s::GramSums)
    A = Symmetric(s.G, :L)
    F = cholesky(A; check = false)
    issuccess(F) || return nothing
    U = F.U
    @inbounds for k in axes(U, 1)
        U[k, k] > GRAM_PIVOT * sqrt(A[k, k]) || return nothing
    end
    return Solution(Matrix(U), F \ s.rhs)
end

# The solution from the rotated rows, or `nothing` when the rows do not determine the
# coefficients. `gram` holds the columns' squared norms.
function solution(s::Rotations, gram::GramSums)
    @inbounds for k in axes(s.R, 1)
        s.R[k, k] > ROTATION_PIVOT * sqrt(gram.G[k, k]) || return nothing
    end
    return Solution(copy(s.R), UpperTriangular(s.R) \ s.z)
end
