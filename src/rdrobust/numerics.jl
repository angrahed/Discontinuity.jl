# Small numerical pieces that follow Mata's conventions.

const SQRT_EPS = sqrt(eps(1.0))

# Mata's missing value is NaN here; a division by zero, which Mata also makes missing, gives
# ±Inf, so both count as missing. Mata's min() and max() skip missing values.
ismiss(v::Real) = isnan(v) || isinf(v)
mmin(vs::Real...) = (r = [v for v in vs if !ismiss(v)]; isempty(r) ? NaN : minimum(r))
mmax(vs::Real...) = (r = [v for v in vs if !ismiss(v)]; isempty(r) ? NaN : maximum(r))

# Mata's invsym() of a matrix of full rank is its inverse.
symmetric_inverse(A::AbstractMatrix{Float64}) = Matrix(inv(Symmetric(Matrix(A), :L)))

# The covariates' coefficients, inverting as covs_drop asks: cholinv (0), invsym (1) or pinv (2).
function covariate_coefficients(ZWZ::AbstractMatrix{Float64}, ZWY::AbstractMatrix{Float64}, coll::Int)
    if coll == 0
        inv_ = cholinv(ZWZ)
        inv_ === nothing && return fill(NaN, size(ZWY))
        return inv_ * ZWY
    elseif coll == 1
        return invsym(ZWZ)[1] * ZWY            # Mata's invsym (src/binsreg/stata.jl)
    end
    return mata_pinv(ZWZ) * ZWY
end
