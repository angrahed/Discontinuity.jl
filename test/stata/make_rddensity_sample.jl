# Writes test/fixtures/rddensity_sample.csv, a made-up sample whose density jumps at the cutoff,
# for the rddensity fixtures: `xj` on (20, 80) with cutoff 50, with 40 per cent of the
# observations below it and 60 per cent above, and a few missing values; `xh` is `xj` heaped on
# whole numbers, so that it has mass points as well as the jump.
# Values are rounded to four decimals, so Julia and Stata read the same doubles from the text.
#
#     julia --project=. test/stata/make_rddensity_sample.jl

using Random

function sample(n; seed = 20261130)
    rng = Xoshiro(seed)
    rows = Vector{Vector{String}}()
    for id in 1:n
        x = rand(rng) < 0.4 ? 50 - 30 * rand(rng)^1.1 : 50 + 30 * rand(rng)^0.9
        x = round(x; digits = 4)
        h = rand(rng) < 0.3 ? round(x) : x
        cols = Any[id, x, h]
        id % 211 == 0 && (cols[2] = missing)
        id % 307 == 0 && (cols[3] = missing)
        push!(rows, [v === missing ? "" : string(v) for v in cols])
    end
    return rows
end

open(joinpath(@__DIR__, "..", "fixtures", "rddensity_sample.csv"), "w") do io
    println(io, "id,xj,xh")
    for r in sample(1200)
        println(io, join(r, ','))
    end
end
