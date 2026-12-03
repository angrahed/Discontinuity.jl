# Writes test/fixtures/binsglm_sample.csv, a made-up sample for the binsglm, binslogit and
# binsprobit fixtures: a running variable `x` on (-1, 1), `xd` (the same rounded to 51 mass
# points), controls `z1` and `z2`, and outcomes for each family: `yb` and `ybd` (0 or 1, logistic
# in x and in xd), `yc` (counts), `yg` (positive, gamma) and `yn` (normal). Clusters `cl`,
# sampling weights `w`, frequency weights `fw` and three groups `g`, with a few missing values in
# `yb`, `z1` and `cl`. Values are rounded to six decimals, so Julia and Stata read the same
# doubles from the text.
#
#     julia --project=. test/stata/make_binsglm_sample.jl

using Random

logistic(v) = 1 / (1 + exp(-v))

# A Poisson draw by inversion (the means here are below 10).
function poisson(rng, m)
    k, p, u = 0, exp(-m), rand(rng)
    c = p
    while u > c
        k += 1
        p *= m / k
        c += p
    end
    return k
end

function sample(n; seed = 20261201)
    rng = Xoshiro(seed)
    r6(v) = round(v; digits = 6)
    rows = Vector{Vector{String}}()
    for id in 1:n
        x = r6(2rand(rng) - 1)
        xd = round(x * 25) / 25
        z1 = r6(randn(rng) + 0.5x)
        z2 = r6(rand(rng))
        index(v) = -0.3 + 1.2v - 0.8v^2 + 0.6(v >= 0) + 0.5z1
        yb = Int(rand(rng) < logistic(index(x)))
        ybd = Int(rand(rng) < logistic(index(xd)))
        yc = poisson(rng, exp(0.2 + 0.6x - 0.4x^2 + 0.3(x >= 0) + 0.3z1 - 0.2z2))
        # Gamma with shape 2: the sum of two exponential draws.
        yg = r6(max(exp(0.5 + 0.4x + 0.3(x >= 0) + 0.2z1) / 2 * (randexp(rng) + randexp(rng)), 1e-3))
        yn = r6(0.5 + 0.8x - 0.3x^2 + 0.4(x >= 0) + 0.2z1 + 0.3randn(rng))
        cl = rand(rng, 1:60)
        w = round(0.5 + rand(rng); digits = 3)
        fw = 1 + id % 3
        g = rand(rng, 1:3)
        cols = Any[id, x, xd, yb, ybd, yc, yg, yn, z1, z2, cl, w, fw, g]
        # A few missing values, so that every function's handling of them is tested.
        id % 397 == 0 && (cols[4] = missing)                    # yb
        id % 503 == 0 && (cols[9] = missing)                    # z1
        id % 701 == 0 && (cols[11] = missing)                   # cl
        push!(rows, [v === missing ? "" : string(v) for v in cols])
    end
    return rows
end

const HEADER = ["id", "x", "xd", "yb", "ybd", "yc", "yg", "yn", "z1", "z2", "cl", "w", "fw", "g"]

open(joinpath(@__DIR__, "..", "fixtures", "binsglm_sample.csv"), "w") do io
    println(io, join(HEADER, ','))
    for r in sample(1500)
        println(io, join(r, ','))
    end
end
