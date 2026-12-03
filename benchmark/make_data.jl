# Writes benchmark/data/bench_<n>.csv, a made-up RD sample of n rows, for stata_bench.do and
# bench.jl. Values are rounded to six decimals so both read the same doubles.
#
#     julia --project=.. make_data.jl 100000

using Random
n = parse(Int, ARGS[1])
rng = Xoshiro(20261130 + n)
mkpath(joinpath(@__DIR__, "data"))
open(joinpath(@__DIR__, "data", "bench_$n.csv"), "w") do io
    println(io, "y,x,z,cl")
    for i in 1:n
        x = round(2rand(rng) - 1; digits = 6)
        z = round(randn(rng); digits = 6)
        y = round(0.5 + 0.8x - 0.3x^2 + 0.4(x >= 0) + 0.2z + 0.3randn(rng); digits = 6)
        println(io, y, ',', x, ',', z, ',', rand(rng, 1:200))
    end
end
