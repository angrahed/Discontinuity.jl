# The first port of rddensity, rdbwdensity, lpdensity, lpbwdensity and the density plot, which
# followed Stata's ado and Mata code step by step (30 November 2026). The package was then
# redesigned; this copy is kept, frozen, as a reference the tests compare the redesign with on
# data the Stata fixtures do not cover, and in 256-bit arithmetic where Stata loses precision.
module DensityReference

using LinearAlgebra
using Printf: @printf, @sprintf
using Random
using StatsAPI
using StatsFuns: normcdf, norminvcdf, normpdf, binomccdf, binomlogpdf
using Tables
using RecipesBase: @recipe, @series

include("rddensity/common.jl")
include("rddensity/constants.jl")
include("rddensity/mata.jl")
include("rddensity/fv.jl")
include("rddensity/rdbwdensity.jl")
include("rddensity/binomial.jl")
include("rddensity/estimate.jl")
include("rddensity/lpdensity.jl")
include("rddensity/lpbwdensity.jl")
include("rddensity/plot.jl")

end
