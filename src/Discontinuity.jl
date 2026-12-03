"""
    Discontinuity

Regression-discontinuity designs in Julia: local-polynomial estimation and inference with
data-driven bandwidths ([`rdrobust`](@ref), [`rdbwselect`](@ref), [`rdplot`](@ref)), tests of
manipulation of the running variable ([`rddensity`](@ref), [`rdbwdensity`](@ref)) and binned
scatter regressions ([`binsreg`](@ref) and its companions).

The code is a port of the Stata packages rdrobust 11.1.1 (Calonico, Cattaneo, Farrell and
Titiunik), rddensity 3.0 and lpdensity 3.0.1 (Cattaneo, Jansson and Ma) and binsreg 2.2
(Cattaneo, Crump, Farrell and Feng). Like them, it is free software under the GNU General
Public License, version 3.
"""
module Discontinuity

using LinearAlgebra
using Printf: @printf, @sprintf
using Random
using Statistics
using StatsAPI
using StatsAPI: coef, vcov, stderror, coefnames, confint, coeftable, nobs
using StatsBase: CoefTable
using StatsFuns: normccdf, normcdf, norminvcdf, normpdf, tdistinvcdf
using Tables
using RecipesBase: @recipe, @series
using PrecompileTools: @compile_workload, @setup_workload

export DiscontinuityError
export coef, vcov, stderror, coefnames, confint, coeftable, nobs

include("common.jl")

# Each component's entry file includes its own files and exports its own names.
include("rdrobust/rdrobust.jl")
include("rddensity/rddensity.jl")
include("binsreg/binsreg.jl")

include("precompile.jl")

end
