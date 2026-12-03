# The manipulation test, ported from rddensity.ado (programs rddensityEST and rddensity) in
# rddensity 3.0, a Stata package by Matias D. Cattaneo, Michael Jansson and Xinwei Ma. It is
# free software under the GNU General Public License, version 3, and so is this port.

"""
    RDDensity

Result of [`rddensity`](@ref). The fields carry what Stata leaves in `e()`, under its names:

- `c`, `p`, `q`; `N_l`, `N_r` (observations on each side) and `N_h_l`, `N_h_r` (within the
  bandwidths); `h_l`, `h_r` (the bandwidths);
- `f_ql`, `f_qr`, `se_ql`, `se_qr` (the densities on each side from the fit of order `q`, with
  their standard errors), `se_q`, `T_q` and `pv_q` (the robust test of equal densities);
- `f_pl`, `f_pr`, `se_pl`, `se_pr`, `se_p`, `T_p`, `pv_p`: the same from the fit of order `p`,
  computed with `all = true` and `NaN` otherwise;
- `runningvar`, `kernel`, `bwmethod`, `vce`, `precision`.

Also kept: the options the plot of [`rdplotdensity`](@ref) reuses (`fitselect`, `masspoints`,
`regularize`, `nlocalmin`, `nuniquemin`), `masspoints_flag` (whether the estimates were adjusted
for repeated values), `binomial` (the [`RDDensityBinomial`](@ref) tests, or `nothing`) and `x`
(the sample of the running variable).
"""
struct RDDensity
    c::Float64
    p::Int
    q::Int
    N_l::Int
    N_r::Int
    N_h_l::Int
    N_h_r::Int
    h_l::Float64
    h_r::Float64
    f_ql::Float64
    f_qr::Float64
    se_ql::Float64
    se_qr::Float64
    se_q::Float64
    pv_q::Float64
    T_q::Float64
    f_pl::Float64
    f_pr::Float64
    se_pl::Float64
    se_pr::Float64
    se_p::Float64
    pv_p::Float64
    T_p::Float64
    runningvar::String
    kernel::Symbol
    bwmethod::Symbol
    vce::Symbol
    precision::Symbol
    fitselect::Symbol
    all::Bool
    masspoints::Bool
    masspoints_flag::Bool
    regularize::Bool
    nlocalmin::Int
    nuniquemin::Int
    binomial::Union{Nothing,RDDensityBinomial}
    x::Vector{Float64}
end

StatsAPI.nobs(r::RDDensity) = r.N_l + r.N_r

"""
    rddensity(table, x; kw...)
    rddensity(x::AbstractVector; kw...)

The manipulation test of Cattaneo, Jansson and Ma: local-polynomial estimates of the density of
the running variable on each side of the cutoff, a test that they are equal, and binomial tests
of the share of observations below the cutoff in small windows around it. A port of Stata's
`rddensity` (rddensity 3.0); observations with a missing running variable are dropped.

Keywords, as Stata's options:

- `c = 0`: the cutoff;
- `p = 2` (1 to 7), the order of the fit, and `q = p + 1`, the order of the fit for the robust
  test (`q = 0` also means `p + 1`);
- `fitselect = :unrestricted` (`:restricted` imposes equal derivatives above the first on both
  sides), `kernel = :triangular` (`:epanechnikov`, `:uniform`), `vce = :jackknife` (`:plugin`);
- `h`: the bandwidth, a number or a `(left, right)` tuple; a side left at 0 or `nothing` is
  chosen by [`rdbwdensity`](@ref), with `bwselect = :comb` (the median of each side's, the
  difference's and the sum's bandwidth; `:each`, `:diff`, `:sum`);
- `all = false`: also report the test from the fit of order `p`;
- `masspoints = true`: adjust for repeated values; `regularize = true`, `nlocalmin = 20 + p + 1`,
  `nuniquemin = 20 + p + 1`: keep the selected bandwidths within the data and wide enough for
  that many observations and distinct values on each side;
- `precision = :double` (`:single` reads the running variable as Stata's float);
- the binomial tests: `binomial = true`; `bino_n = 20` observations on each side in the first
  window or `bino_w` its half-length (a number or a `(left, right)` tuple); `bino_nw = 10`
  windows, growing by `bino_nstep` observations or by `bino_wstep` (a number or a tuple), or by
  default in equal steps up to the bandwidth; `bino_p = 0.5`, the probability under the null.

The density plot is [`rdplotdensity`](@ref).
"""
rddensity(table, x::Union{Symbol,AbstractString}; kw...) =
    rddensity(column(table, x); runningvar = String(x), kw...)

function rddensity(x::AbstractVector; c::Real = 0, p::Integer = 2, q::Integer = p + 1,
                   fitselect = :unrestricted, kernel = :triangular, h = nothing, bwselect = :comb,
                   vce = :jackknife, all::Bool = false, masspoints::Bool = true,
                   regularize::Bool = true, nlocalmin::Integer = 20 + p + 1,
                   nuniquemin::Integer = 20 + p + 1, precision = :double, binomial::Bool = true,
                   bino_n::Integer = 20, bino_nstep::Integer = 0, bino_w = nothing,
                   bino_wstep = nothing, bino_nw::Integer = 10, bino_p::Real = 0.5,
                   runningvar::AbstractString = "x")
    xs = density_sample(x, precision)
    q = q == 0 ? Int(p) + 1 : Int(q)
    o = density_options(xs, Float64(c), Int(p), q, kernel, fitselect, vce, precision)
    c, p, kernel, fitselect, vce, precision = o.c, o.p, o.kernel, o.fitselect, o.vce, o.precision
    nlocalmin = nlocalmin < 0 ? 20 + p + 1 : Int(nlocalmin)
    nuniquemin = nuniquemin < 0 ? 20 + p + 1 : Int(nuniquemin)

    hl, hr = option_pair(h, "h()")
    hl < 0 && fail("hl() must be a positive real number.")
    hr < 0 && fail("hr() must be a positive real number.")
    fitselect === :restricted && hl != hr && fail("hl() and hr() must be equal in the restricted model.")
    bwselect = option_symbol(bwselect)
    bwselect in (:each, :diff, :sum, :comb) || fail("bwselect() incorrectly specified.")
    fitselect === :restricted && bwselect === :each && fail("bwselect(each) is not available in the restricted model.")
    vce === :plugin && q > 8 && fail("vce(plugin) has kernel constants for q() up to 8 only.")
    check_binomial(bino_n, bino_nstep, bino_w, bino_wstep, bino_nw, bino_p)

    bwmethod = (h === nothing || hl == 0 || hr == 0) ? bwselect : :manual
    t = density_test(xs, c, p, q, kernel, fitselect, vce, hl, hr, bwselect, all, masspoints,
                     regularize, nlocalmin, nuniquemin, precision)
    hl, hr, Nl, Nr, Nlh, Nrh, fq, fp = t.hl, t.hr, t.Nl, t.Nr, t.Nlh, t.Nrh, t.fq, t.fp

    hl > c - o.x_min && @warn "Bandwidth hl greater than the range of the data."
    hr > o.x_max - c && @warn "Bandwidth hr greater than the range of the data."
    (Nlh < 20 || Nrh < 20) && @warn "Bandwidth h may be too small."

    # rddensity: the binomial tests use the bandwidths as e() returns them, through a macro.
    h_l, h_r = stata_macro(hl), stata_macro(hr)
    bino = binomial ? binomial_tests(xs, c, Nl, Nr, h_l, h_r, bino_n, bino_nstep, bino_w,
                                     bino_wstep, bino_nw, Float64(bino_p)) : nothing

    return RDDensity(c, p, q, Nl, Nr, Nlh, Nrh, h_l, h_r,
                     fq.f_l, fq.f_r, fq.se_l, fq.se_r, fq.se, fq.pv, fq.T,
                     fp.f_l, fp.f_r, fp.se_l, fp.se_r, fp.se, fp.pv, fp.T,
                     String(runningvar), kernel, bwmethod, vce, precision, fitselect, all,
                     masspoints, t.masspoints_flag, regularize, nlocalmin, nuniquemin, bino, xs)
end

# rddensityEST from the bandwidth selection to the test statistics (ado lines 187-273), for a
# sample of any floating-point type: the tests repeat ill-conditioned fits in extended precision.
# A bandwidth of 0 is chosen by rdbwdensity; the chosen ones reach the estimation through local
# macros, which round them.
function density_test(xs::AbstractVector{T}, c, p, q, kernel, fitselect, vce, hl, hr, bwselect,
                      all, masspoints, regularize, nlocalmin, nuniquemin, precision) where {T}
    if hl == 0 || hr == 0
        out = bwdensity(xs, c, p, kernel, fitselect, vce, regularize, nlocalmin, nuniquemin,
                        masspoints, precision, "").h[:, 1]
        hl == 0 && (hl = stata_macro(bw_pick(out, bwselect, fitselect, 1)))
        hr == 0 && (hr = stata_macro(bw_pick(out, bwselect, fitselect, 2)))
    end

    # The Mata block (ado lines 220-261): the empirical distribution function, with each value's
    # last rank at mass points, regressed on the running variable within the bandwidths.
    N = length(xs)
    Nl = count(<(c), xs)
    Nr = N - Nl
    X = sort!(stata_store(xs .- c, precision))
    masspoints_flag = masspoints && any(X[i+1] == X[i] for i in 1:N-1)
    Y = T.(0:N-1) ./ (N - 1)
    if masspoints_flag
        _, freq, _, last = mata_unique(X)
        Y = mata_rep(Y[last], freq)
    end
    h_mask = [-hl <= v <= hr for v in X]
    Nlh = count(i -> h_mask[i] && X[i] < 0, eachindex(X))
    Nrh = count(h_mask) - Nlh
    Nlh < 5 && fail("Not enough observations on the left to perform calculations.")
    Nrh < 5 && fail("Not enough observations on the right to perform calculations.")
    Y = Y[h_mask]
    X = X[h_mask]
    fit(order) = rddensity_fv(Y, X, Nl, Nr, Nlh, Nrh, hl, hr, order, 1, kernel, fitselect, vce, masspoints_flag)
    fq = test_statistics(fit(q))
    fp = all ? test_statistics(fit(p)) : map(_ -> NaN, fq)
    return (; hl, hr, Nl, Nr, Nlh, Nrh, fq, fp, masspoints_flag)
end

# A bandwidth given as nothing, a number or a (left, right) pair; 0 means "select".
function option_pair(h, name)
    h === nothing && return (0.0, 0.0)
    h isa Real && return (Float64(h), Float64(h))
    if h isa Union{Tuple,AbstractVector}
        length(h) == 1 && return (Float64(h[1]), Float64(h[1]))
        length(h) == 2 && return (Float64(something(h[1], 0)), Float64(something(h[2], 0)))
    end
    fail("$name only accepts two inputs.")
end

# rddensityEST (ado lines 197-211): the bandwidth of one side from rdbwdensity's four, in the
# order left, right, difference, sum. The median of three is the sum less the smallest and the
# largest, `a+b+d - min() - max()`, which Stata's expression parser evaluates as
# (a + b) + ((d - min) - max); the order decides the last bit, and so whether a bandwidth that
# equals an observation keeps it.
function bw_pick(out::AbstractVector, bwselect::Symbol, fitselect::Symbol, side::Int)
    bwselect === :each && return out[side]
    bwselect === :diff && return out[3]
    bwselect === :sum && return out[4]
    fitselect === :restricted && return min(out[3], out[4])
    a, b, d = out[side], out[3], out[4]
    return (a + b) + ((d - min(a, b, d)) - max(a, b, d))
end

# rddensityEST (ado lines 244-256): the densities, standard errors and the test from fV.
function test_statistics(fV::AbstractMatrix)
    T = fV[3, 1] / mata_sqrt(fV[3, 2])
    return (f_l = fV[1, 1], f_r = fV[2, 1], se_l = mata_sqrt(fV[1, 2]), se_r = mata_sqrt(fV[2, 2]),
            se = mata_sqrt(fV[3, 2]), T = T, pv = 2 * normcdf(-abs(T)))
end
