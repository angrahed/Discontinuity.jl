# Ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng), Stata files binsglm.ado,
# binslogit.ado and binsprobit.ado with their helpers binsglm_fit and binsglm_plotmat and the
# Mata functions binsreg_linkinv, binsreg_linkinv1 and binsreg_linkinv2, and from the variance
# formulas of the estimators they call, Stata's glm, logit and probit. GNU General Public
# License, version 3.
#
# binsglm, binslogit and binsprobit: binscatter estimation of a generalised linear model. The
# option logic, bin selection and knots are binsreg's (binsreg_data in fit.jl, with a GLMModel);
# this file holds the fits, by Newton's method on a LocalDesign, and the plotted values, the
# inverse link of the fitted index with delta-method standard errors.

# ----------------------------------------------------------------------------------------
# Families and links

# A family: its variance function. The negative binomial's alpha is `k`.
struct GLMFamily
    name::Symbol            # :gaussian, :binomial, :poisson, :gamma, :igaussian or :nbinomial
    k::Float64
end

# A link, with its power for the power and odds-power links and Stata's title (e(linkt)).
struct GLMLink
    kind::Symbol            # :identity, :log, :logit, :probit, :cloglog, :loglog, :logc, :power, :opower
    power::Float64
    title::String
end

# family = :binomial, "poisson", (:nbinomial, 2), ... as glm's family() takes them.
function glmfamily(f)
    name, arg = f isa Tuple ? (f[1], length(f) > 1 ? f[2] : nothing) : (f, nothing)
    s = lowercase(String(name))
    fam = s in ("gaussian", "normal") ? :gaussian :
          s in ("binomial", "bernoulli") ? :binomial :
          s == "poisson" ? :poisson :
          s == "gamma" ? :gamma :
          s in ("igaussian", "inormal", "ivg") ? :igaussian :
          s == "nbinomial" ? :nbinomial :
          fail("family() must specify a built-in glm family supported by binsglm: :gaussian, :binomial, :poisson, :gamma, :igaussian or :nbinomial.")
    k = NaN
    if fam === :binomial
        arg === nothing || arg == 1 || fail("Binomial denominators other than one are not supported by binsglm.")
    elseif fam === :nbinomial
        k = arg === nothing ? 1.0 : arg isa Real && arg > 0 ? Float64(arg) :
            fail("family = (:nbinomial, k) takes a positive k (glm's `nbinomial ml` is not supported)")
    elseif arg !== nothing
        fail("family = :$fam takes no argument")
    end
    return GLMFamily(fam, k)
end

# link = nothing (canonical), :logit, (:power, 0.5), ... as glm's link() takes them, mapped as
# glm maps them: power 0 is the log link, power -1 the reciprocal, odds power 0 the logit.
function glmlink(l, fam::GLMFamily)
    if l === nothing
        fam.name === :gaussian && return GLMLink(:identity, 1.0, "Identity")
        fam.name === :binomial && return GLMLink(:logit, 0.0, "Logit")
        fam.name === :poisson && return GLMLink(:log, 0.0, "Log")
        fam.name === :gamma && return GLMLink(:power, -1.0, "Reciprocal")
        fam.name === :igaussian && return GLMLink(:power, -2.0, "Power(-2)")
        fail("The canonical negative-binomial link is not supported; specify another link().")
    end
    name, a = l isa Tuple ? (l[1], length(l) > 1 ? l[2] : nothing) : (l, nothing)
    s = lowercase(String(name))
    if s in ("power", "opower")
        a isa Real || fail("link = (:$s, a) needs a number a")
        a = Float64(a)
        s == "opower" && return a == 0 ? GLMLink(:logit, 0.0, "Logit") : GLMLink(:opower, a, "Odds power")
        a == 0 && return GLMLink(:log, 0.0, "Log")
        a == -1 && return GLMLink(:power, -1.0, "Reciprocal")
        return GLMLink(:power, a, a == -2 ? "Power(-2)" : "Power")
    end
    a === nothing || fail("link = :$s takes no argument")
    s == "identity" && return GLMLink(:identity, 1.0, "Identity")
    s == "log" && return GLMLink(:log, 0.0, "Log")
    s == "reciprocal" && return GLMLink(:power, -1.0, "Reciprocal")
    s == "logit" && return GLMLink(:logit, 0.0, "Logit")
    s == "probit" && return GLMLink(:probit, NaN, "Probit")
    s == "cloglog" && return GLMLink(:cloglog, NaN, "Complementary log–log")
    s == "loglog" && return GLMLink(:loglog, NaN, "Log-log")
    s == "logc" && return GLMLink(:logc, NaN, "Log complement")
    fail("link() must specify a built-in glm link supported by binsglm.")
end

# a^b, missing (NaN) where Mata's power of a negative number to a fraction is missing.
spow(a::Float64, b::Float64) = a < 0 && !isinteger(b) ? NaN : a^b

# The inverse link and its first two derivatives in the index, as binsreg_linkinv,
# binsreg_linkinv1 and binsreg_linkinv2 compute them.
function linkinv(l::GLMLink, η::Float64)
    k = l.kind
    k === :identity && return η
    k === :log && return exp(η)
    k === :logit && return 1 / (1 + exp(-η))
    k === :probit && return normcdf(η)
    k === :cloglog && return -expm1(-exp(η))
    k === :loglog && return exp(-exp(-η))
    k === :logc && return -expm1(η)
    k === :power && return spow(η, 1 / l.power)
    z = spow(1 + l.power * η, 1 / l.power)                    # odds power
    return z / (1 + z)
end

function linkinv1(l::GLMLink, η::Float64)
    k = l.kind
    k === :identity && return 1.0
    k === :log && return exp(η)
    k === :logit && (μ = 1 / (1 + exp(-η)); return μ * (1 - μ))
    k === :probit && return normpdf(η)
    k === :cloglog && return exp(η - exp(η))
    k === :loglog && return exp(-η) * exp(-exp(-η))
    k === :logc && return -exp(η)
    p = l.power
    k === :power && return (1 / p) * spow(η, 1 / p - 1)
    q = 1 + p * η
    return spow(q, 1 / p - 1) / (1 + spow(q, 1 / p))^2
end

function linkinv2(l::GLMLink, η::Float64)
    k = l.kind
    k === :identity && return 0.0
    k === :log && return exp(η)
    k === :logit && (μ = 1 / (1 + exp(-η)); return μ * (1 - μ) * (1 - 2μ))
    k === :probit && return -η * normpdf(η)
    k === :cloglog && return exp(η - exp(η)) * (1 - exp(η))
    k === :loglog && return exp(-η) * exp(-exp(-η)) * (exp(-η) - 1)
    k === :logc && return -exp(η)
    p = l.power
    k === :power && return (1 / p) * (1 / p - 1) * spow(η, 1 / p - 2)
    q = 1 + p * η
    z, z1, z2 = spow(q, 1 / p), spow(q, 1 / p - 1), (1 - p) * spow(q, 1 / p - 2)
    return z2 / (1 + z)^2 - 2 * z1^2 / (1 + z)^3
end

# The link itself, for the starting values.
function linkfun(l::GLMLink, μ::Float64)
    k = l.kind
    k === :identity && return μ
    k === :log && return log(μ)
    k === :logit && return log(μ / (1 - μ))
    k === :probit && return norminvcdf(μ)
    k === :cloglog && return log(-log1p(-μ))
    k === :loglog && return -log(-log(μ))
    k === :logc && return log1p(-μ)
    k === :power && return spow(μ, l.power)
    return (spow(μ / (1 - μ), l.power) - 1) / l.power
end

# The means a link is defined at, as an open interval (the power link with power -1 also
# leaves out zero, which `startmean` sees to).
function linkdomain(l::GLMLink)
    k = l.kind
    k in (:logit, :probit, :cloglog, :loglog, :opower) && return 0.0, 1.0
    k === :log && return 0.0, Inf
    k === :logc && return -Inf, 1.0
    k === :power && !(l.power == 1 || l.power == -1) && return 0.0, Inf
    return -Inf, Inf
end

# The outcomes at the edge of a family's range, which no finite index fits when the link puts
# that mean at infinity: 0 for counts and the binomial, 1 for the binomial (NaN for none).
function outcomelimits(f::GLMFamily)
    f.name === :binomial && return 0.0, 1.0
    f.name in (:poisson, :nbinomial) && return 0.0, NaN
    return NaN, NaN
end

# The variance function and its derivative.
function variance(f::GLMFamily, μ::Float64)
    n = f.name
    n === :gaussian && return 1.0, 0.0
    n === :binomial && return μ * (1 - μ), 1 - 2μ
    n === :poisson && return μ, 1.0
    n === :gamma && return μ^2, 2μ
    n === :igaussian && return μ^3, 3μ^2
    return μ + f.k * μ^2, 1 + 2 * f.k * μ                      # negative binomial
end

# One observation's deviance, the objective the fit minimises; Inf where the mean is outside
# the family's range.
xlogy(x::Float64, y::Float64) = x == 0 ? 0.0 : x * log(y)
function devunit(f::GLMFamily, y::Float64, μ::Float64)
    n = f.name
    isfinite(μ) || return Inf
    n === :gaussian && return (y - μ)^2
    μ > 0 || return Inf
    n === :binomial && return μ < 1 ? 2 * (xlogy(y, y / μ) + xlogy(1 - y, (1 - y) / (1 - μ))) : Inf
    n === :poisson && return 2 * (xlogy(y, y / μ) - (y - μ))
    n === :gamma && return 2 * (-log(y / μ) + (y - μ) / μ)
    n === :igaussian && return (y - μ)^2 / (μ^2 * y)
    k = f.k
    return 2 * (xlogy(y, y / μ) - (y + 1 / k) * log((1 + k * y) / (1 + k * μ)))
end

# Families whose dispersion is one; glm estimates the others' by Pearson's chi-squared.
fixedscale(f::GLMFamily) = f.name in (:binomial, :poisson, :nbinomial)

# glm's checks of the outcome.
function checkoutcome(f::GLMFamily, y::AbstractVector{Float64})
    n = f.name
    n === :binomial && any(v -> v < 0 || v > 1, y) && fail("the outcome must lie in [0, 1] for family = :binomial")
    n in (:poisson, :nbinomial) && any(<(0), y) && fail("the outcome has negative values")
    n in (:gamma, :igaussian) && any(<=(0), y) && fail("the outcome has nonpositive values")
    return nothing
end

# ----------------------------------------------------------------------------------------
# The model

"""
    GLMModel

The generalised linear model that [`binsglm`](@ref), [`binslogit`](@ref) and
[`binsprobit`](@ref) fit within bins: a family, a link, and whether the plotted values are the
conditional mean (the inverse link of the index) or, with `nolink`, the index itself.
"""
struct GLMModel <: BinsModel
    cmd::Symbol             # :binsglm, :binslogit or :binsprobit
    family::GLMFamily
    link::GLMLink
    transform::Bool
end

# Stata's logit and probit read any nonzero outcome as one; glm takes the outcome as it is.
glmoutcome(m::GLMModel, y::AbstractVector{Float64}) = m.cmd === :binsglm ? y : [Float64(v != 0) for v in y]

# The variance estimators of glm, logit and probit: :robust (the default), :cluster, :oim, :opg.
model_vce(::GLMModel, ::Nothing) = nothing                  # left to the caller's default
function model_vce(::GLMModel, v)
    s = lowercase(String(v))
    s in ("robust", "r") && return :robust
    s in ("cluster", "cl", "clu", "clus", "clust", "cluste") && return :cluster
    s == "oim" && return :oim
    s == "opg" && return :opg
    fail("vce = :$v is not one of :robust, :cluster, :oim and :opg")
end

# Bin selection runs least squares. The ado-files mean to give binsregselect vce(ols) for oim
# and opg (their local `vce_select`) but pass vce(oim) itself, which regress rejects when the
# selector does not override it; this port passes :ols.
select_vce(::GLMModel, vce::Symbol) = vce in (:oim, :opg) ? :ols : vce

absorbs(::GLMModel, ::BinsData) = false

# ----------------------------------------------------------------------------------------
# The fit

const GLM_MAXITER = 100

# The maximum-likelihood fit of a generalised linear model on a local design, without a
# constant (as the ado-files run glm, logit and probit with `nocon`), and the variance Stata
# reports: :oim, the inverse of the observed information (times the dispersion for families
# whose scale glm estimates); :robust, the sandwich with N/(N - 1); :cluster, with G/(G - 1);
# :opg, the inverse outer product of the scores. Every sum is over the rows of the local
# design, so a step costs (p + 1 + controls)^2 a row. Rows whose cluster is missing (code 0)
# are left out. Columns collinear with earlier ones are omitted (zero coefficient and
# variance), as _rmcoll omits them.
#
# A spline column under which every outcome is at the edge of the family's range (a bin of
# zeros, or of ones for a binary outcome) has no finite coefficient: the likelihood rises as
# the fitted mean there goes to 0 or 1. `glmdegenerate` finds such columns before the fit. Their
# rows, which the limit fits exactly, are left out of the fit of the other columns; their
# coefficient is the link of the limit (-Inf or Inf) and their variance zero, and the callers
# report the limit without a standard error.
function glmfit(y::AbstractVector{Float64}, L::LocalDesign, wt::Weights, m::GLMModel; vce::Symbol,
                cluster::Union{Nothing,AbstractVector{Int}} = nothing)
    vce === :cluster && cluster === nothing && fail("vce = :cluster needs a cluster column")
    vce in (:oim, :opg) && wt.kind === :pweight && fail("vce = :$vce is not allowed with pweights")
    n, k = nrows(L), ncols(L)
    rows = vce === :cluster && any(==(0), cluster) ? findall(!=(0), cluster) : (1:n)
    fw = wt.kind === :fweight
    c = hasweights(wt) ? wt.w : ones(n)                     # case weights
    yv = glmoutcome(m, y)
    limits, rows = glmdegenerate(yv, L, m, rows)
    ndeg = count(!iszero, limits)
    ndeg > 0 && @warn "The outcome is at the edge of its range (0, or 1 for a binary outcome) for every observation under $ndeg basis function$(ndeg == 1 ? "" : "s"): the fit there is the limit itself, reported without a standard error."
    _, kept = invsym(symmetrise!(crossprod!(zeros(k, k), nothing, L, i -> c[i], yv, rows)))
    K = findall(kept)
    if isempty(K)
        ndeg > 0 || fail("no columns left to fit")
        return RegFit(limits, zeros(k, k))                  # every row is fitted by a limit
    end
    s = zeros(n)              # dl/deta, without the dispersion
    h = zeros(n)              # -d2l/deta2

    β, dev = glmstart(yv, L, c, m, rows, h, K)

    # Newton's method with the observed information (the expected one where the observed is
    # not positive definite), halving steps that raise the deviance, until two Newton steps in
    # a row would move no coefficient by more than 1e-10 of its size. The step measured is
    # Newton's own, before any halving: a step halved until it no longer moves the coefficients
    # is a fit that cannot go on, not one that has arrived.
    small = 0
    for iter in 1:GLM_MAXITER
        glmweights!(s, h, yv, L, β, m, rows, false)
        F = cholesky(Symmetric(glminformation(L, h, c, yv, rows)[K, K]); check = false)
        if !issuccess(F)
            glmweights!(s, h, yv, L, β, m, rows, true)
            F = cholesky(Symmetric(glminformation(L, h, c, yv, rows)[K, K]); check = false)
            issuccess(F) || fail("the GLM fit failed: the information matrix is singular")
        end
        δ = F \ glmscore(L, s, c, rows)[K]
        t = 1.0
        βnew, devnew = β, dev
        lower = false
        for _ in 1:50
            βnew = copy(β)
            βnew[K] .+= t .* δ
            devnew = glmdeviance(yv, L, βnew, c, m, rows)
            lower = devnew <= dev + 1e-12 * (1 + abs(dev))
            lower && break
            t /= 2
        end
        step = maximum(abs(δ[j]) / (1 + abs(β[K[j]])) for j in eachindex(K))
        (lower && (t * step > 1e-13 || step <= 1e-10)) ||
            fail("the GLM fit did not converge: no step lowers the deviance (is the outcome perfectly predicted by a control, or over part of the range of x?)")
        β, dev = βnew, devnew
        small = step <= 1e-10 ? small + 1 : 0
        small >= 2 && break
        iter == GLM_MAXITER &&
            fail("the GLM fit did not converge in $GLM_MAXITER iterations (is the outcome perfectly predicted by a control, or over part of the range of x?)")
    end
    fit = glmvariance(yv, L, β, c, fw, m, rows, s, h, K; vce, cluster)
    ndeg > 0 && (fit.b .+= limits)
    return fit
end

# The spline columns without a finite coefficient: every row the column touches has the outcome
# at one edge of the family's range, and the link puts that mean at an infinite index (so the
# column's own coefficient takes the fit there, whatever the other columns hold). Rows such a
# column touches are fitted exactly in the limit and drop out, which can leave a neighbouring
# column with rows of one kind only: the search repeats until no column is added. Returns each
# column's limit on the index scale (0 for a column that stays in the fit) and the rows left.
function glmdegenerate(yv::AbstractVector{Float64}, L::LocalDesign, m::GLMModel, rows)
    k = ncols(L)
    limits = zeros(k)
    lo, hi = outcomelimits(m.family)
    ηlo = isnan(lo) ? NaN : linkfun(m.link, lo)
    ηhi = isnan(hi) ? NaN : linkfun(m.link, hi)
    (L.nb > 0 && (isinf(ηlo) || isinf(ηhi))) || return limits, rows
    active = falses(nrows(L))
    active[rows] .= true
    touched, atlo, athi = zeros(Int, L.ns), zeros(Int, L.ns), zeros(Int, L.ns)
    negative = falses(L.ns)
    found = false
    while true
        fill!(touched, 0); fill!(atlo, 0); fill!(athi, 0)
        @inbounds for i in rows
            active[i] || continue
            for a in 1:L.nb
                v = L.V[a, i]
                v == 0 && continue
                j = L.first[i] + a - 1
                touched[j] += 1
                v < 0 && (negative[j] = true)
                yv[i] == lo && (atlo[j] += 1)
                yv[i] == hi && (athi[j] += 1)
            end
        end
        added = false
        for j in 1:L.ns
            (limits[j] != 0 || touched[j] == 0 || negative[j]) && continue
            if isinf(ηlo) && atlo[j] == touched[j]
                limits[j] = ηlo
            elseif isinf(ηhi) && athi[j] == touched[j]
                limits[j] = ηhi
            else
                continue
            end
            added = true
        end
        added || break
        found = true
        @inbounds for i in rows
            active[i] || continue
            for a in 1:L.nb
                L.V[a, i] != 0 && limits[L.first[i]+a-1] != 0 && (active[i] = false; break)
            end
        end
    end
    return limits, found ? [i for i in rows if active[i]] : rows
end

# A mean to start row i from: glm's (y + mean of y) / 2, or (y + 0.5) / 2 for a binary outcome,
# where the link is defined there, else `inside`, a mean within the link's domain.
function startmean(fam::GLMFamily, link::GLMLink, y::Float64, ybar::Float64, inside::Float64)
    μ = fam.name === :binomial ? (y + 0.5) / 2 : (y + ybar) / 2
    lo, hi = linkdomain(link)
    return lo < μ < hi && !(link.kind === :power && link.power == -1 && μ == 0) ? μ : inside
end

# Start as glm does: one weighted least-squares step from mu = (y + mean of y) / 2, or
# (y + 0.5) / 2 for a binary outcome. A row whose start lies outside the link's domain (a
# negative outcome under the log link, say) starts from the mean of y instead, or from a value
# inside the domain when that mean is outside too. If the step leaves the family's range, the
# fit starts from a constant mean. Returns the coefficients and their deviance.
function glmstart(yv, L::LocalDesign, c, m::GLMModel, rows, h, K)
    fam, link = m.family, m.link
    k = ncols(L)
    wsum = sum(c[i] for i in rows)
    ybar = sum(c[i] * yv[i] for i in rows) / wsum
    lo, hi = linkdomain(link)
    inside = lo < ybar < hi && ybar != 0 ? ybar :
             isfinite(hi) ? (isfinite(lo) ? (lo + hi) / 2 : hi - 0.5) :
             (a = sum(c[i] * abs(yv[i]) for i in rows) / wsum; a > 0 ? a : 1.0)
    r = zeros(k)
    @inbounds for i in rows
        μ = startmean(fam, link, yv[i], ybar, inside)
        η = linkfun(link, μ)
        μ1 = linkinv1(link, η)
        h[i] = μ1^2 / first(variance(fam, μ))
        z = η + (yv[i] - μ) / μ1
        for a in 1:L.nb+L.nd
            r[colof(L, i, a)] += c[i] * h[i] * z * L.V[a, i]
        end
    end
    β = zeros(k)
    F = cholesky(Symmetric(glminformation(L, h, c, yv, rows)[K, K]); check = false)
    issuccess(F) && (β[K] = F \ r[K])
    dev = issuccess(F) ? glmdeviance(yv, L, β, c, m, rows) : Inf
    isfinite(dev) && return β, dev
    # A constant mean: the index link(inside) in every row, fitted by least squares (exactly
    # when the columns span a constant, as a spline basis does).
    η0 = linkfun(link, inside)
    fill!(r, 0.0)
    @inbounds for i in rows
        h[i] = 1.0
        for a in 1:L.nb+L.nd
            r[colof(L, i, a)] += c[i] * η0 * L.V[a, i]
        end
    end
    β = zeros(k)
    β[K] = cholesky(Symmetric(glminformation(L, h, c, yv, rows)[K, K])) \ r[K]
    dev = glmdeviance(yv, L, β, c, m, rows)
    isfinite(dev) || fail("the starting values of the GLM fit are outside the family's range")
    return β, dev
end

# Each row's score s = dl/deta and information h = -d2l/deta2 at β, without the dispersion:
# observed, as glm's Newton-Raphson takes it, or expected (`fisher`).
function glmweights!(s, h, yv, L::LocalDesign, β, m::GLMModel, rows, fisher::Bool)
    fam, link = m.family, m.link
    η = predict(L, β)
    @inbounds for i in rows
        μ, μ1 = linkinv(link, η[i]), linkinv1(link, η[i])
        v, dv = variance(fam, μ)
        s[i] = (yv[i] - μ) * μ1 / v
        t1 = μ1^2 / v
        h[i] = fisher ? t1 : t1 - (μ - yv[i]) * (t1 / v * dv - linkinv2(link, η[i]) / v)
    end
    return s, h
end

function glmdeviance(yv, L::LocalDesign, β, c, m::GLMModel, rows)
    η = predict(L, β)
    return sum(c[i] * devunit(m.family, yv[i], linkinv(m.link, η[i])) for i in rows)
end

glminformation(L::LocalDesign, h, c, yv, rows) =
    symmetrise!(crossprod!(zeros(ncols(L), ncols(L)), nothing, L, i -> c[i] * h[i], yv, rows))

function glmscore(L::LocalDesign, s, c, rows)
    r = zeros(ncols(L))
    @inbounds for i in rows, a in 1:L.nb+L.nd
        r[colof(L, i, a)] += c[i] * s[i] * L.V[a, i]
    end
    return r
end

# The variance at the estimates β.
function glmvariance(yv, L::LocalDesign, β, c, fw::Bool, m::GLMModel, rows, s, h, K; vce::Symbol, cluster)
    k = ncols(L)
    glmweights!(s, h, yv, L, β, m, rows, false)
    F = cholesky(Symmetric(glminformation(L, h, c, yv, rows)[K, K]); check = false)
    issuccess(F) || fail("the GLM fit failed: the information matrix is not positive definite at the estimates")
    Ainv = zeros(k, k)
    Ainv[K, K] = inv(F)
    N = fw ? sum(c[i] for i in rows) : Float64(length(rows))
    phi = 1.0
    if !fixedscale(m.family)
        η = predict(L, β)
        pearson = 0.0
        for i in rows
            μ = linkinv(m.link, η[i])
            pearson += c[i] * (yv[i] - μ)^2 / first(variance(m.family, μ))
        end
        phi = pearson / (N - length(K))
    end
    if vce === :oim
        V = phi .* Ainv
    elseif vce === :robust
        meat = symmetrise!(crossprod!(zeros(k, k), nothing, L, i -> (fw ? c[i] : c[i]^2) * s[i]^2, yv, rows))
        V = (N / (N - 1)) .* (Ainv * meat * Ainv)
    elseif vce === :cluster
        meat, G = clustermeat(L, i -> c[i] * s[i], cluster, rows)
        V = (G / (G - 1)) .* (Ainv * meat * Ainv)
    else                                                    # :opg
        # glm forms the outer product with _robust2, which multiplies it by N/(N - 1); ml,
        # behind logit and probit, does not.
        M = symmetrise!(crossprod!(zeros(k, k), nothing, L, i -> c[i] * s[i]^2, yv, rows))
        m.cmd === :binsglm && (M .*= N / (N - 1))
        V = zeros(k, k)
        V[K, K] = phi^2 .* inv(cholesky(Symmetric(M[K, K])))
    end
    return RegFit(β, (V .+ V') ./ 2)
end

# ----------------------------------------------------------------------------------------
# The binscatter hooks of binsreg_data

# binsglm_fit: the GLM fit of a spline of degree p with s smoothness constraints, and the bin
# means of x when the grid has them (`dotsmean`). Unlike binsreg it always fits (`ymean` is
# ignored).
function spline_fit(m::GLMModel, g::BinsData, kmat, xcat, p::Int, s::Int, vce::Symbol; ymean::Bool,
                    dotsmean::Bool)
    nbins = length(kmat) - 1
    xmean = nothing
    if dotsmean
        bins_ = binranges(xcat, nbins)
        xmean = binxmeans(g, bins_, [j for j in 1:nbins if !isempty(bins_[j])])
    end
    S = Spline(kmat, p, s)
    fit = glmfit(g.y, LocalDesign(S, g.x, xcat, 0, g.W), g.wt, m; vce, cluster = g.cl)
    ns = ncols(S)
    any(j -> fit.b[j] == 0 && fit.V[j, j] == 0, 1:ns) && @warn "Some basis functions are dropped."
    return (b = fit.b, V = fit.V, xmean = xmean)
end

# The few-observations case: the conditional mean in each bin (or the index, with nolink) and
# its delta-method standard error.
function fewobs_fit(m::GLMModel, g::BinsData, xcat, nbins::Int, wvec::Vector{Float64}, vce::Symbol,
                    withse::Bool; quiet::Bool = false, deriv::Int = 0)
    deriv > 0 && warnif(quiet, "deriv(0 0) is used.")
    nw = length(wvec)
    fit = glmfit(g.y, LocalDesign(dummyspline(nbins), g.x, xcat, 0, g.W), g.wt, m; vce, cluster = g.cl)
    η = fit.b[1:nbins] .+ (nw > 0 ? dot(fit.b[nbins+1:nbins+nw], wvec) : 0.0)
    b = m.transform ? linkinv.(Ref(m.link), η) : η
    withse || return b, nothing
    Xm = nw > 0 ? hcat(Matrix{Float64}(I, nbins, nbins), repeat(wvec', nbins)) : Matrix{Float64}(I, nbins, nbins)
    se = predse(Xm, fit.V)
    m.transform && (se .*= linkinv1.(Ref(m.link), η))
    se[isinf.(η)] .= NaN                    # a bin fitted by its limit has no standard error
    return b, se
end

# binsglm_plotmat: as binsreg_plotmat, with the inverse link applied to the index at the
# controls' values and the delta method for the standard errors. With nolink it is
# binsreg_plotmat.
function plotmat(m::GLMModel, fit, cval::Float64, knot, J::Int, p::Int, s::Int, deriv::Int, type::Symbol,
                 ngrid::Int, wvec::Vector{Float64}, avar::Bool, usexmean::Bool; hdmethod::Bool = false)
    ns = nseries(p, s, J)
    # The fit of a bin's level at the bin means takes one coefficient a bin: with an empty bin
    # (which only masspoints = :off or :nolocalcheck lets through) there is no such fit, and
    # Stata's binsglm_plotmat stops on a subscript error.
    p == 0 && usexmean && length(fit.xmean[1]) != ns &&
        fail("There are empty bins: the fit at the bin means needs observations in every bin. Specify a smaller number in nbins().")
    limits = [isinf(v) ? v : 0.0 for v in view(fit.b, 1:ns)]
    any(!iszero, limits) || return plotvalues(m, fit, cval, knot, J, p, s, deriv, type, ngrid, wvec, avar, usexmean)
    # Columns fitted by a limit (glmdegenerate): the other columns give the values, and a point
    # such a column reaches takes the limit, 0 or 1 (the index's -Inf or Inf with nolink),
    # without a standard error. A derivative there, or a level where limits of both signs meet,
    # is missing.
    rest = (b = [isinf(v) ? 0.0 : v for v in fit.b], V = fit.V, xmean = fit.xmean)
    t = plotvalues(m, rest, cval, knot, J, p, s, deriv, type, ngrid, wvec, avar, usexmean)
    X0 = spdes(t.x, knot, t.binid, p, 0, s)
    for r in eachindex(t.x)
        low = any(j -> limits[j] == -Inf && X0[r, j] != 0, 1:ns)
        high = any(j -> limits[j] == Inf && X0[r, j] != 0, 1:ns)
        (low || high) || continue
        if hasproperty(t, :fit)
            isnan(t.fit[r]) && continue                     # an inner knot the fit leaves out
            η = low ? -Inf : Inf
            t.fit[r] = deriv > 0 || (low && high) ? NaN : m.transform ? linkinv(m.link, η) : η
        else
            t.l[r] = t.r[r] = NaN
        end
    end
    return t
end

# The plotted values of a fit whose coefficients are all finite.
function plotvalues(m::GLMModel, fit, cval::Float64, knot, J::Int, p::Int, s::Int, deriv::Int, type::Symbol,
                    ngrid::Int, wvec::Vector{Float64}, avar::Bool, usexmean::Bool)
    m.transform || return plotmat(LeastSquares(), fit, cval, knot, J, p, s, deriv, type, ngrid, wvec, avar, usexmean)
    F(η) = linkinv(m.link, η)
    F1(η) = linkinv1(m.link, η)
    F2(η) = linkinv2(m.link, η)
    nw = length(wvec)
    ns = nseries(p, s, J)
    coef = fit.b
    bmat = coef[1:ns]
    interval = type === :ci || type === :cb
    ex, ek, eb = Float64[], Bool[], Int[]
    if usexmean
        append!(ex, fit.xmean[2]); append!(ek, falses(length(fit.xmean[1]))); append!(eb, fit.xmean[1])
    end
    gk, gb = Bool[], Int[]
    if ngrid != 0
        gx, gk, gb = grids(knot, ngrid)
        append!(ex, gx); append!(ek, gk); append!(eb, gb)
    end
    wval = nw > 0 ? dot(wvec, coef[ns+1:ns+nw]) : 0.0
    if p == 0
        # Constant within bins (deriv is 0): the fit of each point's bin, missing at the knots.
        fitv = Float64[]
        usexmean && append!(fitv, bmat)
        ngrid != 0 && append!(fitv, [k ? NaN : bmat[j] for (k, j) in zip(gk, gb)])
        η = fitv .+ wval
        if !interval
            out = F.(η)
        else
            Xm = nw > 0 && !avar ? hcat(Matrix{Float64}(I, ns, ns), repeat(wvec', ns)) : nothing
            semat = Xm === nothing ? sqrt.(diag(fit.V)[1:ns]) : predse(Xm, fit.V)
            se = Float64[]
            usexmean && append!(se, semat)
            ngrid != 0 && append!(se, [k ? NaN : semat[j] for (k, j) in zip(gk, gb)])
            lo = F.(η) .- (F1.(η) .* se) .* cval
            hi = F.(η) .+ (F1.(η) .* se) .* cval
        end
    else
        Xm = spdes(ex, knot, eb, p, deriv, s)
        Xm0 = deriv == 0 ? Xm : spdes(ex, knot, eb, p, 0, s)
        xb = Xm * bmat
        if !interval
            out = deriv == 0 ? F.(xb .+ wval) : F1.(Xm0 * bmat .+ wval) .* xb
        elseif avar
            η0 = Xm0 * bmat .+ wval
            se = F1.(η0) .* predse(Xm, fit.V[1:ns, 1:ns])
            f = deriv == 0 ? F.(xb .+ wval) : F1.(η0) .* xb
            lo, hi = f .- cval .* se, f .+ cval .* se
        else
            r = size(Xm, 1)
            if deriv == 0
                Xw = nw > 0 ? hcat(Xm, repeat(wvec', r)) : Xm
                se = F1.(xb .+ wval) .* predse(Xw, fit.V)
                f = F.(xb .+ wval)
            else
                Xm0w = nw > 0 ? hcat(Xm0, repeat(wvec', r)) : Xm0
                Xmw = nw > 0 ? hcat(Xm, zeros(r, nw)) : Xm
                η0 = Xm0w * coef
                G = F2.(η0) .* xb .* Xm0w .+ F1.(η0) .* Xmw
                se = predse(G, fit.V)
                f = F1.(η0) .* xb
            end
            lo, hi = f .- cval .* se, f .+ cval .* se
        end
    end
    if !interval
        (type === :dots || (s == 0 || s - deriv <= 0)) && (out[ek] .= NaN)
        return (x = ex, isknot = ek, binid = eb, fit = out)
    end
    if type === :ci || (s == 0 || s - deriv <= 0)
        lo[ek] .= NaN
        hi[ek] .= NaN
    end
    return (x = ex, isknot = ek, binid = eb, l = lo, r = hi)
end

# The global polynomial fit and its confidence interval: a GLM in 1, x, ..., x^P and the
# controls, its conditional mean (or the derivative of it, or the index with nolink).
function polyfit(m::GLMModel, g::BinsData, kmat, nbins, P::Int, deriv::Int, ngrid::Int, cigrid::Int,
                 wvec::Vector{Float64}, vce::Symbol, alpha::Float64)
    nw = length(wvec)
    n = length(g.x)
    X = hcat(ones(n), powercols(g.x, P), g.W)
    fit = glmfit(g.y, LocalDesign(nothing, g.x, Int[], 0, X), g.wt, m; vce, cluster = g.cl)
    b, V = fit.b, fit.V
    F(η) = linkinv(m.link, η)
    F1(η) = linkinv1(m.link, η)
    F2(η) = linkinv2(m.link, η)
    # The derivative's columns, and the level's for the chain rule.
    function designs(x)
        r = length(x)
        Xm = hcat(zeros(r, deriv), [x .^ (i - deriv) .* derivfactor(i, deriv) for i in deriv:P]...)
        Xm0 = hcat([x .^ i for i in 0:P]...)
        if nw > 0
            Xm = hcat(Xm, deriv == 0 ? repeat(wvec', r) : zeros(r, nw))
            Xm0 = hcat(Xm0, repeat(wvec', r))
        end
        return Xm, Xm0
    end
    gx, gk, gb = grids(kmat, ngrid)
    Xm, Xm0 = designs(gx)
    xb = Xm * b
    fitv = !m.transform ? xb : deriv == 0 ? F.(xb) : F1.(Xm0 * b) .* xb
    polyT = (x = gx, isknot = gk, binid = gb, fit = fitv)
    cigrid == 0 && return polyT, nothing
    cx, ck, cbin = grids(kmat, cigrid)
    Xm, Xm0 = designs(cx)
    xb = Xm * b
    if !m.transform
        f, se = xb, predse(Xm, V)
    elseif deriv == 0
        f, se = F.(xb), F1.(xb) .* predse(Xm, V)
    else
        η0 = Xm0 * b
        f = F1.(η0) .* xb
        se = predse(F2.(η0) .* xb .* Xm0 .+ F1.(η0) .* Xm, V)
    end
    z = norminvcdf(alpha)
    lo, hi = f .- se .* z, f .+ se .* z
    lo[ck] .= NaN
    hi[ck] .= NaN
    return polyT, (x = cx, isknot = ck, binid = cbin, l = lo, r = hi)
end

# ----------------------------------------------------------------------------------------
# binsglm, binslogit, binsprobit

"""
    Binsglm

What [`binsglm`](@ref), [`binslogit`](@ref) and [`binsprobit`](@ref) return: the fields of a
[`Binsreg`](@ref) (what Stata leaves in e(), with the plot data `dots`, `line`, `poly`,
`polyci`, `ci`, `cb` and `bins` as tables and `groups` by group), and the model: `cmd`
(`"binsglm"`, `"binslogit"` or `"binsprobit"`), `family` and `link` (symbols, `power` the
link's power and `alpha` the negative binomial's), Stata's titles `familyt` and `linkt`, and
`nolink` (whether the plotted values are the index rather than the conditional mean).
`plot(result)` draws the binscatter with Plots.jl.
"""
struct Binsglm <: Binscatter
    N::Float64
    level::Float64
    deriv::Int
    dots_p::MaybeInt
    dots_s::MaybeInt
    line_p::MaybeInt
    line_s::MaybeInt
    ci_p::MaybeInt
    ci_s::MaybeInt
    cb_p::MaybeInt
    cb_s::MaybeInt
    cval_by::Vector{Float64}
    nbins_by::Vector{Int}
    Nclust_by::Vector{MaybeInt}
    Ndist_by::Vector{MaybeInt}
    N_by::Vector{Float64}
    imse_var_rot::Vector{Float64}
    imse_bsq_rot::Vector{Float64}
    imse_var_dpi::Vector{Float64}
    imse_bsq_dpi::Vector{Float64}
    groups::Vector{BinsregGroup}
    dots::Union{Nothing,NamedTuple}
    line::Union{Nothing,NamedTuple}
    poly::Union{Nothing,NamedTuple}
    polyci::Union{Nothing,NamedTuple}
    ci::Union{Nothing,NamedTuple}
    cb::Union{Nothing,NamedTuple}
    bins::NamedTuple
    yname::String
    xname::String
    byname::Union{Nothing,String}
    selectmethod::String
    placement::String
    selection::Symbol
    binsp::MaybeInt
    binss::MaybeInt
    cmd::String
    family::Symbol
    link::Symbol
    power::Float64
    alpha::Float64
    familyt::String
    linkt::String
    nolink::Bool
end

function Binsglm(r::Binsreg, m::GLMModel, familyt::String)
    Binsglm((getfield(r, f) for f in fieldnames(Binsreg))..., String(m.cmd), m.family.name, m.link.kind,
            m.link.power, m.family.k, familyt, m.link.title, !m.transform)
end

"""
    binsglm(table, y, x; family = :gaussian, link = nothing, nolink = false, w = nothing, by = nothing, kw...)
    binsglm(y, x; family = :gaussian, link = nothing, kw...)

Binscatter estimation of a generalised linear model, as Stata's `binsglm` (binsreg 2.2,
Cattaneo, Crump, Farrell and Feng): the conditional mean of `y` given `x` (or its first
derivative), through the inverse link of a spline in `x` within bins, as dots, a line,
pointwise confidence intervals and a uniform confidence band, controlling for `w` and
optionally by group. With `nolink = true` the plotted values are the index (the linear
predictor) instead, and any `deriv` is allowed.

`family` is `:gaussian`, `:binomial` (a 0/1 or fractional outcome), `:poisson`, `:gamma`,
`:igaussian` or `(:nbinomial, k)`; `link` is `nothing` (the canonical link), `:identity`,
`:log`, `:logit`, `:probit`, `:cloglog`, `:loglog`, `:logc`, `:reciprocal`, `(:power, a)` or
`(:opower, a)`, as glm takes them. The fits are maximum likelihood, by Newton's method on the
spline basis's non-zero values row by row, converged to machine precision.

The other keywords are [`binsreg`](@ref)'s, except that `weighttype` is `:pweight` (the
default) or `:fweight`, and `vce` is `:robust` (the default), `:cluster` (with `cluster`),
`:oim` or `:opg`. Bins are selected by binsregselect, as in Stata. These commands have no
`absorb`.

Where every outcome under a basis function is at the edge of the family's range (a bin of
zeros, or of ones for a binary outcome) the likelihood has no maximum: the fitted mean there
goes to 0 or 1. The plotted value is that limit (`-Inf` or `Inf` for the index with `nolink`),
its confidence interval is `NaN`, and a warning says so; the other basis functions are fitted
on the remaining observations. Stata's commands omit such a bin's column and plot the inverse
link of zero there (0.5 for a logit). A fit that does not converge for another reason (a
control that predicts the outcome perfectly, say) is an error.
"""
function binsglm(table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                 family = :gaussian, link = nothing, nolink::Bool = false, w = nothing, by = nothing,
                 weights = nothing, weighttype = :pweight, cluster = nothing, kw...)
    @nospecialize
    m = glmmodel(:binsglm, family, link, nolink)
    checkweights(weights, weighttype)
    d = binsdata(table, y, x; w, weights, weighttype, cluster, by)
    return binsglm_data(d, m; kw...)
end

function binsglm(y::AbstractVector, x::AbstractVector; family = :gaussian, link = nothing, nolink::Bool = false,
                 w = nothing, by = nothing, weights = nothing, weighttype = :pweight, cluster = nothing, kw...)
    @nospecialize
    m = glmmodel(:binsglm, family, link, nolink)
    checkweights(weights, weighttype)
    d = vectordata(y, x, w, weights, weighttype, cluster, by)
    return binsglm_data(d, m; kw...)
end

"""
    binslogit(table, y, x; nolink = false, w = nothing, by = nothing, kw...)
    binslogit(y, x; kw...)

Binscatter estimation of a logit model, as Stata's `binslogit` (binsreg 2.2): the probability
that `y` is not zero given `x`, or with `nolink = true` the log odds. Keywords are
[`binsglm`](@ref)'s without `family` and `link`.
"""
binslogit(args...; kw...) = binsbinary(:binslogit, :logit, args...; kw...)

"""
    binsprobit(table, y, x; nolink = false, w = nothing, by = nothing, kw...)
    binsprobit(y, x; kw...)

Binscatter estimation of a probit model, as Stata's `binsprobit` (binsreg 2.2): the
probability that `y` is not zero given `x`, or with `nolink = true` the probit index.
Keywords are [`binsglm`](@ref)'s without `family` and `link`.
"""
binsprobit(args...; kw...) = binsbinary(:binsprobit, :probit, args...; kw...)

function binsbinary(cmd::Symbol, link::Symbol, table, y::Union{Symbol,AbstractString}, x::Union{Symbol,AbstractString};
                    nolink::Bool = false, w = nothing, by = nothing, weights = nothing, weighttype = :pweight,
                    cluster = nothing, kw...)
    @nospecialize
    m = glmmodel(cmd, :binomial, link, nolink)
    checkweights(weights, weighttype)
    d = binsdata(table, y, x; w, weights, weighttype, cluster, by)
    return binsglm_data(d, m; kw...)
end

function binsbinary(cmd::Symbol, link::Symbol, y::AbstractVector, x::AbstractVector; nolink::Bool = false,
                    w = nothing, by = nothing, weights = nothing, weighttype = :pweight, cluster = nothing, kw...)
    @nospecialize
    m = glmmodel(cmd, :binomial, link, nolink)
    checkweights(weights, weighttype)
    d = vectordata(y, x, w, weights, weighttype, cluster, by)
    return binsglm_data(d, m; kw...)
end

function glmmodel(cmd::Symbol, family, link, nolink::Bool)
    fam = glmfamily(family)
    return GLMModel(cmd, fam, glmlink(link, fam), !nolink)
end

# The ado-files take fweights and pweights only.
function checkweights(weights, weighttype)
    weights === nothing && return nothing
    weightkind(weighttype) === :aweight && fail("aweights are not allowed: weighttype is :pweight or :fweight")
    return nothing
end

function binsglm_data(d::BinsData, m::GLMModel; deriv::Integer = 0, kw...)
    deriv > 1 && m.transform &&
        fail("deriv cannot be greater than 1 if the conditional " * (m.cmd === :binsglm ? "mean" : "probability") *
             " is requested.")
    y = glmoutcome(m, d.y)
    checkoutcome(m.family, y)
    familyt = m.family.name === :binomial ? (all(v -> v == 0 || v == 1, y) ? "Bernoulli" : "Binomial") :
              m.family.name === :gaussian ? "Gaussian" : m.family.name === :poisson ? "Poisson" :
              m.family.name === :gamma ? "Gamma" : m.family.name === :igaussian ? "Inverse Gaussian" : "Neg. Binomial"
    r = binsreg_data(d, m; deriv, kw...)
    return Binsglm(r, m, familyt)
end

function showtitle(io::IO, r::Binsglm)
    if r.cmd == "binslogit"
        println(io, "Binscatter plot, logit model")
    elseif r.cmd == "binsprobit"
        println(io, "Binscatter plot, probit model")
    else
        println(io, "Binscatter plot, generalized linear model")
        println(io, "Family: ", r.familyt)
        println(io, "Link: ", r.linkt)
    end
end

Base.show(io::IO, r::Binsglm) = show(io, MIME"text/plain"(), r)
StatsAPI.nobs(r::Binsglm) = r.N
