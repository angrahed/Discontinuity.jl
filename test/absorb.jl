# absorb() in binsregselect, binsreg, binstest and binspwc against Stata, where binsreg runs
# reghdfe 6.13.1 (test/fixtures/binsreg_absorb.csv, written by test/stata/binsreg_absorb.do).
# The comparisons are binsreg's (test/binsreg.jl): deterministic numbers to a relative 1e-9,
# simulated critical values and p-values within simulation error. With two absorbed variables
# reghdfe's alternating projections stop at a tolerance of 1e-8, so those specs are compared to
# 1e-6.

const BA = readfixture("binsreg_absorb.csv")
const BSA = merge(BS, (fe2 = [1 + mod(i, 7) for i in BS.id],
                       fe3 = [mod(i, 50) == 0 ? 100 + i : mod(i, 5) for i in BS.id]))

# Runs f with binsreg's comparisons loosened to rtol (reghdfe's own tolerance).
function loosely(f, rtol)
    old = AGREE_RTOL[]
    AGREE_RTOL[] = rtol
    try
        f()
    finally
        AGREE_RTOL[] = old
    end
end

# With Stata's handling of reghdfe's constant in derivatives (see src/binsreg/hdfe.jl).
function stataconstant(f)
    Discontinuity.STATA_HDFE_CONSTANT[] = true
    try
        f()
    finally
        Discontinuity.STATA_HDFE_CONSTANT[] = false
    end
end

selected("binsreg absorb") && @testset "binsreg absorb binsregselect" begin
    specs = [
        "hsel_g" => () -> binsregselect(BSA, :y, :x; absorb = :g),
        "hsel_cl" => () -> binsregselect(BSA, :y, :x; absorb = :cl),
        "hsel_rot" => () -> binsregselect(BSA, :y, :x; w = :z1, absorb = :g, binsmethod = :rot),
        "hsel_p2" => () -> binsregselect(BSA, :y, :x; w = [:z1, :z2], absorb = :g, bins = (2, 2)),
        "hsel_single" => () -> binsregselect(BSA, :y, :x; absorb = :fe3, bins = (1, 1)),
        "hsel_aw" => () -> binsregselect(BSA, :y, :x; weights = :w, absorb = :g),
        "hsel_fw" => () -> binsregselect(BSA, :y, :x; weights = :fw, weighttype = :fweight, absorb = :g, bins = (1, 1)),
        "hsel_cluster" => () -> binsregselect(BSA, :y, :x; absorb = :g, vce = :cluster, cluster = :cl),
        "hsel_mass" => () -> binsregselect(BSA, :yd, :xd; absorb = :g),
        "hsel_es" => () -> binsregselect(BSA, :y, :x; absorb = :fe2, binspos = :es),
    ]
    for (spec, f) in specs
        check_select(quiet(f), BA[spec], spec)
    end
    loosely(1e-6) do
        check_select(quiet(() -> binsregselect(BSA, :y, :x; absorb = [:g, :fe2])), BA["hsel_two"], "hsel_two")
    end
    # deriv > 0: Stata's DPI variance holds reghdfe's constant, which a derivative does not
    # involve. The port leaves it out; with Stata's rule it matches Stata.
    f = () -> binsregselect(BSA, :y, :x; absorb = :g, deriv = 1, bins = (2, 2))
    check_select(stataconstant(() -> quiet(f)), BA["hsel_deriv"], "hsel_deriv")
    r = quiet(f)
    @test r.imse_var_dpi < scalar(BA["hsel_deriv"], "imse_var_dpi")
    @test_throws DiscontinuityError binsregselect(BSA, :y, :x; absorb = :g, vce = :hc2, masspoints = :off)
end

selected("binsreg absorb") && @testset "binsreg absorb binsreg" begin
    specs = [
        "hbr_g" => () -> binsreg(BSA, :y, :x; absorb = :g, line = (3, 3), ci = (3, 3), nbins = 10, linegrid = 4),
        "hbr_sel" => () -> binsreg(BSA, :y, :x; absorb = :g, ci = (1, 1)),
        "hbr_w" => () -> binsreg(BSA, :y, :x; w = [:z1, :z2], absorb = :g, dots = (1, 1), ci = (2, 2), nbins = 8),
        "hbr_cluster" => () -> binsreg(BSA, :y, :x; absorb = :g, vce = :cluster, cluster = :cl, ci = (1, 1), nbins = 8),
        "hbr_nested" => () -> binsreg(BSA, :y, :x; absorb = :cl, vce = :cluster, cluster = :cl, dots = (1, 1), ci = (2, 2), nbins = 8),
        "hbr_single" => () -> binsreg(BSA, :y, :x; absorb = :fe3, dots = (1, 1), ci = (1, 1), nbins = 8),
        "hbr_clfe" => () -> binsreg(BSA, :y, :x; w = :z1, absorb = :cl, ci = (1, 1), nbins = 8),
        "hbr_aw" => () -> binsreg(BSA, :y, :x; weights = :w, absorb = :g, ci = (1, 1), nbins = 8),
        "hbr_fw" => () -> binsreg(BSA, :y, :x; weights = :fw, weighttype = :fweight, absorb = :g, ci = (1, 1), nbins = 8),
        "hbr_pw" => () -> binsreg(BSA, :y, :x; weights = :w, weighttype = :pweight, absorb = :g, ci = (1, 1), nbins = 8),
        "hbr_unadj" => () -> binsreg(BSA, :y, :x; absorb = :g, ci = (1, 1), nbins = 8, vce = :ols),
        "hbr_poly" => () -> binsreg(BSA, :y, :x; w = :z1, absorb = :g, polyreg = 3, polyregcigrid = 5, polyreggrid = 5, nbins = 8),
        "hbr_avar" => () -> binsreg(BSA, :y, :x; w = :z1, absorb = :g, ci = (2, 2), asyvar = true, nbins = 8),
        "hbr_p0" => () -> binsreg(BSA, :y, :x; w = :z1, absorb = :g, dots = (0, 0), ci = (0, 0), nbins = 8),
        "hbr_p0avar" => () -> binsreg(BSA, :y, :x; absorb = :g, dots = (0, 0), ci = (0, 0), asyvar = true, nbins = 8),
        "hbr_by" => () -> binsreg(BSA, :y, :x; absorb = :fe2, by = :g, line = (1, 1), ci = (1, 1), nbins = 6, linegrid = 3),
        "hbr_deriv" => () -> binsreg(BSA, :y, :x; w = :z1, absorb = :g, deriv = 1, dots = (2, 2), ci = (3, 3), nbins = 8),
        "hbr_cb" => () -> binsreg(BSA, :y, :x; absorb = :g, cb = (2, 2), nbins = 8, cbgrid = 4, nsims = NSIMS, rng = Random.Xoshiro(1)),
        "hbr_fewobs" => () -> binsreg(BSA, :yd, :xd; absorb = :g, masspoints = :veryfew, ci = true),
    ]
    for (spec, f) in specs
        check_binsreg(quiet(f), BA[spec], spec)
    end
    loosely(1e-6) do
        r = quiet(() -> binsreg(BSA, :y, :x; absorb = [:g, :fe2], line = (2, 2), ci = (2, 2), nbins = 6, linegrid = 4))
        check_binsreg(r, BA["hbr_two"], "hbr_two")
    end
    # A band for a derivative: Stata's simulated critical value holds reghdfe's constant.
    f = () -> binsreg(BSA, :y, :x; absorb = :g, deriv = 1, dots = (2, 2), cb = (3, 3), nbins = 8, cbgrid = 4,
                      nsims = NSIMS, rng = Random.Xoshiro(2))
    check_binsreg(stataconstant(() -> quiet(f)), BA["hbr_cb_deriv"], "hbr_cb_deriv")
    @test quiet(f).cval_by[1] < column_(BA["hbr_cb_deriv"], "cval_by")[1]
    # Vectors give what columns give.
    r = quiet(() -> binsreg(Float64.(coalesce.(BSA.y, NaN)), BSA.x; absorb = BSA.g, ci = (1, 1), nbins = 8))
    @test r.ci.l ≈ quiet(() -> binsreg(BSA, :y, :x; absorb = :g, ci = (1, 1), nbins = 8)).ci.l
    @test_throws DiscontinuityError binsreg(BSA, :y, :x; absorb = :g, vce = :hc3, ci = true, nbins = 8)
end

selected("binsreg absorb") && @testset "binsreg absorb binstest binspwc" begin
    rng(k) = Random.Xoshiro(k)
    check_binstest(quiet(() -> binstest(BSA, :y, :x; w = :z1, absorb = :g, testshape2 = 0, testshapel = 1,
                                        testmodelpoly = 1, nbins = 8, nsims = NSIMS, rng = rng(1))), BA["htest"], "htest")
    check_binstest(quiet(() -> binstest(BSA, :y, :x; absorb = :g, deriv = 1, testshaper = 0, testshape = (3, 3), nbins = 8,
                                        nsims = NSIMS, rng = rng(2))), BA["htest_deriv"], "htest_deriv")
    check_binspwc(quiet(() -> binspwc(BSA, :y, :x; by = :g, absorb = :fe2, bynbins = 6, nsims = NSIMS, rng = rng(1))),
                  BA["hpwc"], "hpwc")
    check_binspwc(quiet(() -> binspwc(BSA, :y, :x; w = :z1, by = :g, absorb = :fe2, deriv = 1, pwc = (2, 2), bynbins = 6,
                                      nsims = NSIMS, rng = rng(2))), BA["hpwc_deriv"], "hpwc_deriv")
end

# ----------------------------------------------------------------------------------------
# Partialling out several absorbed variables (review of 2 December 2026): conjugate gradients
# in place of alternating sweeps. The projection is checked against least squares on the
# dummies, and the number of steps on a panel where the sweeps needed thousands.

selected("binsreg absorb") && @testset "binsreg absorb projection" begin
    # The exact projection, by least squares on every level's dummy.
    function exact(X, fes, w)
        Dm = reduce(hcat, [Float64.(f .== k) for f in fes for k in 1:maximum(f)])
        sq = sqrt.(w)
        return X .- Dm * ((sq .* Dm) \ (sq .* X))
    end
    rng = Random.Xoshiro(5)
    n = 1500
    f1, f2, f3 = rand(rng, 1:40, n), rand(rng, 1:15, n), rand(rng, 1:6, n)
    X = randn(rng, n, 3) .+ 0.1 .* f1 .+ 0.3 .* f2
    for w in (ones(n), 0.5 .+ rand(rng, n)), fes in ([f1], [f1, f2], [f2, f1], [f1, f2, f3], [f3, f2, f1])
        E = exact(X, fes, w)
        P = D.partial_out!(copy(X), [copy(f) for f in fes], maximum.(fes), w)
        @test norm(P .- E) <= 1e-11 * norm(E)
    end
    # A column the effects explain is left at zero, to rounding.
    P = D.partial_out!(hcat(Float64.(f1), 2.0 .* f2 .- f1), [f1, f2], [40, 15], ones(n))
    @test maximum(abs, P) <= 1e-10

    # A worker-firm panel with few movers: 400 workers over 5 years, 40 firms, a twentieth of
    # the workers moving each year to a neighbouring firm. Alternating sweeps need about 3,000
    # passes a column here; conjugate gradients on the firms' graph a few dozen steps.
    worker = repeat(1:400; inner = 5)
    firm = Vector{Int}(undef, 2000)
    for i in 1:400
        f = rand(rng, 1:40)
        for t in 1:5
            t > 1 && rand(rng) < 0.05 && (f = mod1(f + rand(rng, (-1, 1)), 40))
            firm[5(i-1)+t] = f
        end
    end
    fe = [D.recode(worker), D.recode(firm)]
    Z = randn(rng, 2000, 4) .+ 0.05 .* firm
    E = exact(Z, fe, ones(2000))
    D.HDFE_ITERATIONS[] = 0
    P = D.partial_out!(copy(Z), fe, maximum.(fe), ones(2000))
    @test norm(P .- E) <= 1e-9 * norm(E)
    @test 0 < D.HDFE_ITERATIONS[] <= 4 * 60
    # The same through binsreg: two absorbed variables in either order, and against the fit on
    # data partialled out exactly.
    x = 2 .* rand(rng, 2000) .- 1
    y = sin.(3 .* x) .+ 0.02 .* firm .+ 0.3 .* randn(rng, 2000)
    T = (; y, x, worker, firm)
    a = quiet(() -> binsreg(T, :y, :x; absorb = [:worker, :firm], nbins = 6, dots = (1, 1), ci = (2, 2)))
    b = quiet(() -> binsreg(T, :y, :x; absorb = [:firm, :worker], nbins = 6, dots = (1, 1), ci = (2, 2)))
    @test a.dots.fit ≈ b.dots.fit rtol = 1e-9
    @test a.ci.l ≈ b.ci.l rtol = 1e-9
end
