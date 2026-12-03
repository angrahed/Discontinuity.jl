# rddensity and rdbwdensity, the manipulation test of Cattaneo, Jansson and Ma, with the parts
# of lpdensity its plot needs (lpdensity, lpbwdensity). Ported from the Stata packages rddensity
# 3.0 and lpdensity 3.0.1 by Matias D. Cattaneo, Michael Jansson and Xinwei Ma, which are free
# software under the GNU General Public License, version 3; so is this port.

using StatsFuns: binomccdf, binomlogpdf

export rddensity, rdbwdensity, rdplotdensity, lpdensity, lpbwdensity
export RDDensity, RDBwDensity, RDDensityPlot, RDDensityBinomial, LPDensity, LPBwDensity

include("constants.jl")
include("mata.jl")
include("basis.jl")
include("sample.jl")
include("fit.jl")
include("rdbwdensity.jl")
include("binomial.jl")
include("estimate.jl")
include("lpdensity.jl")
include("lpbwdensity.jl")
include("plot.jl")
include("show.jl")
