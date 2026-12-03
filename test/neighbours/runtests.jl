# Discontinuity.jl with its neighbours: tables made by Wrangle.jl, charts drawn by Charts.jl.
# Neither is registered, so these tests have an environment of their own, which expects the two
# packages in ../Charts and ../Data beside this one (Julia 1.11 or later, for `[sources]`):
#
#   julia --project=test/neighbours -e 'import Pkg; Pkg.instantiate()'
#   julia --project=test/neighbours test/neighbours/runtests.jl
using Discontinuity, Charts, Wrangle, Test

@testset "Discontinuity.jl with Wrangle.jl and Charts.jl" begin
    @test isempty(intersect(setdiff(names(Discontinuity), names(Discontinuity.StatsAPI)), names(Charts)))
    @test isempty(intersect(setdiff(names(Discontinuity), names(Discontinuity.StatsAPI)), names(Wrangle)))

    n = 2000
    x = [sin(1.3i) for i in 1:n]
    z = [cos(2.1i) for i in 1:n]
    y = 0.5 .+ 0.8 .* x .+ 0.4 .* (x .>= 0) .+ 0.2 .* z .+ 0.3 .* [sin(7.7i) for i in 1:n]
    raw = (; y, x, z, keep = [i % 9 != 0 for i in 1:n])

    @testset "a table from a pipeline" begin
        t = raw |> @pipeline begin
            where(:keep)
            derive(y2 = :y * 2)
        end
        plain = (; y = y[raw.keep], x = x[raw.keep])
        a = rdrobust(t, :y, :x)
        b = rdrobust(plain, :y, :x)
        @test a.tau_cl == b.tau_cl && a.se_tau_rb == b.se_tau_rb
        @test rdrobust(t, :y2, :x).tau_cl ≈ 2a.tau_cl
    end

    @testset "charts" begin
        for m in (rdplot(raw, :y, :x), rdplot(raw, :y, :x; ci = 95), rdplot(raw, :y, :x; ci = 95, shade = true))
            c = chart(m; title = "An RD plot")
            @test occursin("<svg", svg(c))
        end
    end
end
