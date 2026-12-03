# Calls run while the package precompiles, so that first calls are fast. Each component adds
# its own block.

@setup_workload begin
    n = 400
    x = [sin(1.7i) for i in 1:n]                                  # spread over (-1, 1)
    xd = round.(x .* 10) ./ 10                                    # mass points
    z1 = [cos(2.3i) for i in 1:n]
    z2 = [sin(0.37i)^2 for i in 1:n]
    t = [Float64((x[i] >= 0) == (z2[i] < 0.8)) for i in 1:n]
    y = 0.5 .+ 0.8 .* x .+ 0.4 .* (x .>= 0) .+ 0.2 .* z1 .+ 0.3 .* [sin(5.1i) for i in 1:n]
    cl = [i % 25 for i in 1:n]
    w = 1.0 .+ z2
    table = (; y, x, xd, t, z1, z2, cl, w, ymiss = [i % 50 == 0 ? missing : y[i] for i in 1:n])
    @compile_workload Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        # rdrobust: each variance estimator, covariates, fuzzy designs, manual bandwidths,
        # mass points, and the printed table.
        for vce in (:nn, :hc1, :hc3)
            m = rdrobust(table, :y, :x; vce)
            sprint(show, MIME"text/plain"(), m)
        end
        for vce in (:cr1, :cr2, :cr3)
            rdrobust(table, :y, :x; vce, cluster = :cl)
        end
        rdrobust(table, :ymiss, :x; covs = [:z1, :z2], weights = :w, all = true)
        m = rdrobust(table, :y, :x; fuzzy = :t, covs = :z1)
        sprint(show, MIME"text/plain"(), m)
        coeftable(m); confint(m)
        rdrobust(table, :y, :x; h = 0.4, b = 0.6, kernel = :epa, deriv = 1)
        rdrobust(y, x; masspoints = :off)
        rdrobust(y, xd; bwselect = :cerrd)                     # mass points
        # rdbwselect and rdplot.
        b = rdbwselect(table, :y, :x; all = true)
        sprint(show, MIME"text/plain"(), b)
        for binselect in (:esmv, :qs)
            p = rdplot(table, :y, :x; binselect, ci = 95)
            sprint(show, MIME"text/plain"(), p)
        end
        rdplot(table, :y, :x; covs = :z1, p = 1)
        rdrobust(table, [:y, :z1], :x)
        # rddensity, its plot and lpdensity.
        r = rddensity(x)
        sprint(show, MIME"text/plain"(), r)
        rdplotdensity(r)
        rddensity(x; c = 0.1, fitselect = :restricted, vce = :jackknife)
        lpdensity(x)
        # binsreg and its companions: the plain calls from a table and from vectors, groups,
        # weights, clusters and absorbed effects, and the printed tables. The commands run on
        # concrete options, so one call of each kind covers every way of writing its keywords.
        bs = binsreg(table, :y, :x; w = [:z1], line = true, ci = true, cb = true, rng = Random.Xoshiro(1))
        sprint(show, MIME"text/plain"(), bs)
        binsreg(table, :y, :x)
        binsreg(y, x)
        binsreg(y, x; ci = true)
        binsreg(table, :y, :x; by = :t, weights = :w, cluster = :cl, nbins = 8, ci = (2, 2), polyreg = 2)
        binsreg(y, x; by = cl .% 2, nbins = 4, line = (2, 2), cb = (2, 2))             # groups coded by whole numbers
        binsreg(table, :y, :x; absorb = :cl, nbins = 8, ci = (1, 1))
        sprint(show, MIME"text/plain"(), binsregselect(table, :y, :x))
        binsregselect(y, x; w = z1)
        sprint(show, MIME"text/plain"(), binstest(table, :y, :x; testmodelpoly = 1, rng = Random.Xoshiro(1)))
        binstest(y, x; testshape2 = 0, nbins = 8)
        sprint(show, MIME"text/plain"(), binspwc(table, :y, :x; by = :t, rng = Random.Xoshiro(1)))
        binspwc(y, x; by = cl .% 2, bynbins = 6, pwc = (1, 1))
        # binslogit, binsprobit and binsglm.
        bl = binslogit(table, :t, :x; w = [:z1], line = true, ci = true, cb = true, rng = Random.Xoshiro(1))
        sprint(show, MIME"text/plain"(), bl)
        binsprobit(table, :t, :x; nbins = 8, ci = true, polyreg = 2, polyregcigrid = 2, vce = :cluster, cluster = :cl)
        binsglm(3 .* z2, x; family = :poisson, deriv = 1, dots = (1, 1), ci = (2, 2), nbins = 8)
        binslogit(table, :t, :x)
        binslogit(t, x; w = z1)
        # binsqreg: quantile regression with each variance, and the printed table.
        bq = binsqreg(table, :y, :x; w = [:z1], line = true, ci = true, cb = true, rng = Random.Xoshiro(1))
        sprint(show, MIME"text/plain"(), bq)
        binsqreg(table, :y, :x)
        binsqreg(y, x)
        binsqreg(y, x; quantile = 0.25, vce = :iid, ci = (1, 1), nbins = 8)
        binsqreg(y, x; denmethod = :kernel, ci = (1, 1), nbins = 8)
    end
end
