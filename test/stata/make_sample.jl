# Writes test/fixtures/sample.csv, the made-up sample every Stata fixture is computed from.
# Values are rounded to a few decimals, so Julia and Stata read the same doubles from the text.
# The file is committed: Julia's random streams may change between versions, the file may not.
#
#     julia --project=. test/stata/make_sample.jl

using Random

function sample(n; seed = 20261130)
    rng = Xoshiro(seed)
    r6(v) = round(v; digits = 6)
    rows = Vector{Vector{String}}()
    for id in 1:n
        x = r6(2rand(rng) - 1)
        xd = round(x * 25) / 25                                 # 51 values: mass points
        d = x >= 0
        z1 = r6(randn(rng) + 0.5x)
        z2 = r6(rand(rng))
        z3 = Int(rand(rng) < 0.4)
        y = r6(0.5 + 0.8x - 0.3x^2 + 0.4d + 0.2z1 + 0.3randn(rng))
        yd = r6(0.5 + 0.8xd - 0.3xd^2 + 0.4(xd >= 0) + 0.3randn(rng))
        t = Int(rand(rng) < 0.15 + 0.6d + 0.1x)
        yf = r6(0.2 + 0.5x + 0.6t + 0.1z2 + 0.3randn(rng))
        cl = rand(rng, 1:60)
        w = round(0.5 + rand(rng); digits = 3)
        g = rand(rng, 1:3)
        cols = Any[id, x, xd, y, yd, yf, t, z1, z2, z3, cl, w, g]
        # A few missing values, so that every function's handling of them is tested.
        id % 397 == 0 && (cols[4] = missing)                    # y
        id % 503 == 0 && (cols[8] = missing)                    # z1
        id % 701 == 0 && (cols[11] = missing)                   # cl
        push!(rows, [v === missing ? "" : string(v) for v in cols])
    end
    return rows
end

const HEADER = ["id", "x", "xd", "y", "yd", "yf", "t", "z1", "z2", "z3", "cl", "w", "g"]

open(joinpath(@__DIR__, "..", "fixtures", "sample.csv"), "w") do io
    println(io, join(HEADER, ','))
    for r in sample(1500)
        println(io, join(r, ','))
    end
end
