# The first port of binsreg, binsregselect, binstest and binspwc, which followed Stata's ado
# and Mata code step by step (30 November 2026). The package was then redesigned; this copy is
# kept, frozen, as a reference the tests compare the redesign with on data the Stata fixtures
# do not cover.
module BinsregReference

using LinearAlgebra
using Printf: @printf, @sprintf
using Random
using StatsAPI
using StatsFuns: normcdf, norminvcdf, normpdf
using Tables

include("binsreg/common.jl")
include("binsreg/stata.jl")
include("binsreg/splines.jl")
include("binsreg/data.jl")
include("binsreg/select.jl")
include("binsreg/fit.jl")
include("binsreg/binstest.jl")
include("binsreg/binspwc.jl")

end
