using Discontinuity
using DelimitedFiles
using LinearAlgebra
using Logging
using Test

const D = Discontinuity
const FIXTURES = joinpath(@__DIR__, "fixtures")

# Run part of the suite: Pkg.test(test_args = ["rdrobust", "stata"]) runs the testsets whose
# names contain either word.
selected(name) = isempty(ARGS) || any(a -> occursin(lowercase(a), lowercase(name)), ARGS)

# A table from a CSV file: an empty cell is a missing value.
function readtable(path)
    data, header = readdlm(path, ','; header = true)
    column(j) = identity.([v isa AbstractString && isempty(v) ? missing : v for v in data[:, j]])
    return (; (Symbol(h) => column(j) for (j, h) in enumerate(vec(header)))...)
end

const SAMPLE = readtable(joinpath(FIXTURES, "sample.csv"))

# What a fixture do-file wrote: for each spec, a dictionary from the name of an e() scalar,
# or of a matrix element written "name[i j]", to its value. A command that failed has `_rc`.
function readfixture(name)
    raw = readdlm(joinpath(FIXTURES, name), ','; header = true)[1]
    specs = Dict{String,Dict{String,Float64}}()
    for r in axes(raw, 1)
        spec, key, value = string(raw[r, 1]), string(raw[r, 2]), raw[r, 3]
        d = get!(specs, spec, Dict{String,Float64}())
        d[key] = value isa Number ? Float64(value) : NaN          # "." is Stata's missing value
    end
    return specs
end

# A matrix the fixture holds element by element.
function fixturematrix(d::Dict{String,Float64}, name)
    keys_ = [k for k in keys(d) if startswith(k, name * "[")]
    isempty(keys_) && return nothing
    ij = [parse.(Int, split(k[length(name)+2:end-1])) for k in keys_]
    R = maximum(first.(ij)); C = maximum(last.(ij))
    M = fill(NaN, R, C)
    for (k, (i, j)) in zip(keys_, ij)
        M[i, j] = d[k]
    end
    return M
end

quiet(f) = with_logger(f, NullLogger())

include("rdrobust.jl")
include("reference.jl")
include("rddensity.jl")
include("binsreg.jl")
include("absorb.jl")
include("binsglm.jl")
include("binsqreg.jl")
