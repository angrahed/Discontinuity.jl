# binsreg and its companions, ported from binsreg 2.2 (Cattaneo, Crump, Farrell and Feng),
# Stata version, files binsreg.ado, binsregselect.ado, binstest.ado, binspwc.ado, binsqreg.ado,
# binsglm.ado, binslogit.ado, binsprobit.ado and the Mata functions of binsreg_functions.do.
# Like them this code is free software under the GNU General Public License, version 3.

export binsreg, binsregselect, binstest, binspwc, binsqreg, binsglm, binslogit, binsprobit
export Binsreg, BinsregGroup, BinsregSelect, Binstest, Binspwc, Binsqreg, Binsglm

include("stata.jl")        # macros, _pctile, irecode, summarize, regress
include("splines.jl")      # spline bases, grids, bias terms, simulated suprema
include("design.jl")       # regressions on local designs: the spline columns a row touches
include("hdfe.jl")         # absorb(): fixed effects partialled out as reghdfe does
include("data.jl")         # the sample and shared options
include("select.jl")       # binsregselect
include("fit.jl")          # binsreg
include("glm.jl")          # binsglm, binslogit, binsprobit
include("binstest.jl")     # binstest
include("binspwc.jl")      # binspwc
include("show.jl")         # Stata's tables and the plot recipe
include("qreg.jl")         # quantile regression on local designs: qreg and bsqreg
include("binsqreg.jl")     # binsqreg
