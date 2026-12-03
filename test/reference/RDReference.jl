# The first port of rdrobust and rdbwselect, which followed Stata's Mata code step by step
# (30 November 2026). The package was then redesigned; this copy is kept, frozen, as a
# reference the tests compare the redesign with on data the Stata fixtures do not cover.
module RDReference

using LinearAlgebra
using Printf: @printf, @sprintf
using StatsAPI
using StatsBase: CoefTable
using StatsFuns: normccdf, normcdf, norminvcdf
using Tables

include("rdrobust/common.jl")
include("rdrobust/mata.jl")
include("rdrobust/options.jl")
include("rdrobust/bandwidth.jl")
include("rdrobust/estimate.jl")
include("rdrobust/select.jl")

end
