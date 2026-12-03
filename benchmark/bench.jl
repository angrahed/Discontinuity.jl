# Times rdrobust, rdbwselect, rdplot, rddensity, binsregselect, binsreg, binsqreg and binslogit
# on benchmark/data/bench_<n>.csv, checks that the estimates are Stata's
# (benchmark/results/stata_<n>.csv) and prints both times: Julia's as the median of 15 runs
# after a first call, Stata's as the fastest of three.
#
#     julia --project=.. bench.jl 100000

using Discontinuity, DelimitedFiles, Logging, Printf, Statistics
n = parse(Int, ARGS[1])
data, header = readdlm(joinpath(@__DIR__, "data", "bench_$n.csv"), ','; header = true)
T = (; (Symbol(h) => data[:, j] for (j, h) in enumerate(vec(header)))...)
T = merge(T, (; cl = Int.(T.cl), yb = Float64.(T.y .> 0.5)))
ref = readdlm(joinpath(@__DIR__, "results", "stata_$n.csv"), ','; header = true)[1]

calls = [("rdrobust", () -> rdrobust(T, :y, :x)),
         ("rdrobust_hc1", () -> rdrobust(T, :y, :x; vce = :hc1)),
         ("rdrobust_covs", () -> rdrobust(T, :y, :x; covs = :z)),
         ("rdrobust_cr1", () -> rdrobust(T, :y, :x; vce = :cr1, cluster = :cl)),
         ("rdbwselect_all", () -> rdbwselect(T, :y, :x; all = true)),
         ("rdplot", () -> rdplot(T, :y, :x)),
         ("rddensity", () -> rddensity(T, :x)),
         ("binsregselect", () -> binsregselect(T, :y, :x; randcut = 1)),
         ("binsreg", () -> binsreg(T, :y, :x; randcut = 1, line = true, ci = true)),
         ("binsqreg", () -> binsqreg(T, :y, :x; randcut = 1, ci = true)),
         ("binslogit", () -> binslogit(T, :yb, :x; randcut = 1, ci = true))]
first_(v) = v isa AbstractVector ? first(v) : v
@printf("%-16s %10s %10s %8s  %s\n", "command", "Stata (s)", "Julia (s)", "ratio", "largest relative difference")
with_logger(NullLogger()) do
    for (name, f) in calls
        m = f()
        times = [(@elapsed f()) for _ in 1:15]
        t = median(times)
        rows = findall(==(name), ref[:, 1])
        st = Float64(ref[rows[1], 2])
        diff = maximum(abs(Float64(first_(getproperty(m, Symbol(ref[r, 3])))) - Float64(ref[r, 4])) / abs(Float64(ref[r, 4])) for r in rows)
        @printf("%-16s %10.3f %10.4f %8.0f  %.1e\n", name, st, t, st / t, diff)
    end
end
