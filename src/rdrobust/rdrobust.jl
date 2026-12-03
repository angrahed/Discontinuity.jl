# rdrobust, rdbwselect and rdplot: local-polynomial regression-discontinuity estimation and
# inference, bandwidth selection and RD plots. They give the numbers of the Stata package
# rdrobust 11.1.1 by Sebastian Calonico, Matias D. Cattaneo, Max H. Farrell and Rocio Titiunik,
# free software under the GNU General Public License, version 3, from whose code they derive.

export rdrobust, RDRobust, bws, rdbwselect, RDBandwidths, rdplot, RDPlot
export RDKernel, Triangular, Epanechnikov, Uniform

include("numerics.jl")
include("options.jl")
include("design.jl")
include("fit.jl")
include("bandwidth.jl")
include("estimate.jl")
include("outcomes.jl")
include("select.jl")
include("plot.jl")
include("show.jl")
