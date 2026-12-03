* Writes test/fixtures/rddensity.csv: what rddensity and rdbwdensity (3.0), lpdensity and
* lpbwdensity (3.0.1) leave in e(), with the binomial tests rddensity prints and the variables
* its genvars() option creates for the plot, on the made-up samples, one block of rows for each
* specification below.
*
*     cd test/stata && stata-mp -b do rddensity.do && rm rddensity.log

version 16
clear all
set more off
do common.do

* fitrdd "spec" rddensity ...: as fit, then the windows of the binomial tests, the observations
* in each and the two-sided p-value of bitesti, which rddensity prints and does not keep in e().
* The success probability is $binop.
capture program drop fitrdd
program define fitrdd
	gettoken spec 0 : 0
	foreach m in binomTempLeftWindow binomTempRightWindow binomTempLeftN binomTempRightN {
		capture matrix drop `m'
	}
	fit `"`spec'"' `0'
	capture confirm matrix binomTempLeftN
	if _rc exit
	local R = rowsof(binomTempLeftN)
	forvalues i = 1/`R' {
		file write fix `"`spec'"' ",bino_wl[`i' 1]," %24.17g (binomTempLeftWindow[`i', 1]) _n
		file write fix `"`spec'"' ",bino_wr[`i' 1]," %24.17g (binomTempRightWindow[`i', 1]) _n
		file write fix `"`spec'"' ",bino_nl[`i' 1]," %24.17g (binomTempLeftN[`i', 1]) _n
		file write fix `"`spec'"' ",bino_nr[`i' 1]," %24.17g (binomTempRightN[`i', 1]) _n
		local nl = binomTempLeftN[`i', 1]
		local nr = binomTempRightN[`i', 1]
		if (`nl' + `nr' > 0) {
			quietly bitesti `=`nl' + `nr'' `nl' $binop
			file write fix `"`spec'"' ",bino_pv[`i' 1]," %24.17g (r(p)) _n
		}
		else file write fix `"`spec'"' ",bino_pv[`i' 1]," %24.17g (1) _n
	}
end

* fitplot "spec" rddensity ..., plot genvars(pl): as fitrdd, then the plot variables.
capture program drop fitplot
program define fitplot
	gettoken spec 0 : 0
	fitrdd `"`spec'"' `0'
	foreach v in grid bw f cil cir group hist_width hist_center hist_height hist_group hist_endl hist_endr {
		capture confirm variable pl_`v'
		if _rc continue
		forvalues i = 1/`=_N' {
			if !missing(pl_`v'[`i']) {
				file write fix `"`spec'"' ",plot_`v'[`i' 1]," %24.17g (pl_`v'[`i']) _n
			}
		}
	}
	capture drop pl_*
	capture graph drop _all
end

global binop 0.5
file open fix using ../fixtures/rddensity.csv, write replace
file write fix "spec,name,value" _n

import delimited using ../fixtures/sample.csv, asdouble clear
gen double gr = -1.2 + 0.3 * _n if _n <= 7

* rddensity: orders, kernels, models, bandwidth selectors and variance estimators.
fitrdd "default"          rddensity x
fitrdd "all"              rddensity x, all
fitrdd "p1"               rddensity x, p(1) all
fitrdd "p3"               rddensity x, p(3) all
fitrdd "p4q6"             rddensity x, p(4) q(6) all
fitrdd "p7"               rddensity x, p(7) all
fitrdd "q2"               rddensity x, p(2) q(2) all
fitrdd "epa"              rddensity x, kernel(epanechnikov) all
fitrdd "uni"              rddensity x, kernel(uniform) all
foreach bw in each diff sum {
	fitrdd "bw_`bw'"      rddensity x, bwselect(`bw') all
}
fitrdd "restricted"       rddensity x, fitselect(restricted) all
fitrdd "restricted_diff"  rddensity x, fitselect(restricted) bwselect(diff)
fitrdd "restricted_sum"   rddensity x, fitselect(restricted) bwselect(sum) kernel(epanechnikov)
fitrdd "plugin"           rddensity x, vce(plugin) all
fitrdd "plugin_uni"       rddensity x, vce(plugin) kernel(uniform) all
fitrdd "plugin_q5"        rddensity x, vce(plugin) p(2) q(5) all
fitrdd "plugin_epa_each"  rddensity x, vce(plugin) kernel(epanechnikov) bwselect(each)
fitrdd "plugin_restr"     rddensity x, vce(plugin) fitselect(restricted) all
fitrdd "plugin_restr_uni" rddensity x, vce(plugin) fitselect(restricted) kernel(uniform) p(3)
fitrdd "plugin_restr_epa" rddensity x, vce(plugin) fitselect(restricted) kernel(epanechnikov) p(1) all
fitrdd "restricted_p1"    rddensity x, fitselect(restricted) p(1) all
* In the restricted model with p(1) the bias of the sum of the densities is zero; here Stata
* computes it as exactly 0 and gives the sum the narrowest bandwidth. The same test at the
* bandwidth of the difference, which a zero bias of the sum implies:
quietly rdbwdensity x, vce(plugin) fitselect(restricted) kernel(epanechnikov) p(1)
local hdiff = el(e(h), 3, 1)
fitrdd "plugin_restr_epa_hdiff" rddensity x, vce(plugin) fitselect(restricted) kernel(epanechnikov) p(1) all h(`hdiff')

* Cutoffs, manual bandwidths, regularisation, precision.
fitrdd "c02"              rddensity x, c(0.2) all
fitrdd "cm03"             rddensity x, c(-0.3) kernel(uniform)
fitrdd "h03"              rddensity x, h(0.3) all
fitrdd "h0304"            rddensity x, h(0.3 0.4) all
fitrdd "h04_0"            rddensity x, h(0.4 0)
fitrdd "h03_restricted"   rddensity x, h(0.3) fitselect(restricted)
fitrdd "h2"               rddensity x, h(2)
fitrdd "h003"             rddensity x, h(0.03)
fitrdd "noregularize"     rddensity x, noregularize all
fitrdd "nlocalmin0"       rddensity x, nlocalmin(0) nuniquemin(0)
fitrdd "nlocalmin300"     rddensity x, nlocalmin(300)
fitrdd "nuniquemin300"    rddensity x, nuniquemin(300) p(1)
fitrdd "nomasspoints"     rddensity x, nomasspoints
fitrdd "single"           rddensity x, precision(single) all
fitrdd "single_c"         rddensity x, precision(single) c(0.1) h(0.35)

* The binomial tests.
fitrdd "bino_n"           rddensity x, bino_n(35)
fitrdd "bino_nstep"       rddensity x, bino_nstep(15)
fitrdd "bino_n_nstep"     rddensity x, bino_n(10) bino_nstep(7) bino_nw(12)
fitrdd "bino_w"           rddensity x, bino_w(0.05)
fitrdd "bino_w2"          rddensity x, bino_w(0.05 0.08) bino_nw(4)
fitrdd "bino_wstep"       rddensity x, bino_wstep(0.02)
fitrdd "bino_w_wstep"     rddensity x, bino_w(0.01 0.02) bino_wstep(0.02 0.03) bino_nw(6)
fitrdd "bino_w_nstep"     rddensity x, bino_w(0.04) bino_nstep(20)
fitrdd "bino_nw1"         rddensity x, bino_nw(1)
fitrdd "bino_nw3_h05"     rddensity x, bino_nw(3) h(0.5)
fitrdd "bino_wide"        rddensity x, bino_n(200)
fitrdd "nobinomial"       rddensity x, nobinomial
fitrdd "bino_empty"       rddensity x, bino_w(0.00001) bino_wstep(0.00001) bino_nw(3)
global binop 0.4
fitrdd "bino_p04"         rddensity x, bino_p(0.4)
global binop 0.65
fitrdd "bino_p065"        rddensity x, bino_p(0.65) bino_n(60) bino_nw(4)
global binop 0.95
fitrdd "bino_p095"        rddensity x, bino_p(0.95) bino_n(3) bino_nstep(2) bino_nw(5)
global binop 0.1
fitrdd "bino_p01"         rddensity x, bino_p(0.1) bino_w(0.002) bino_wstep(0.003) bino_nw(5)
global binop 0.5

* Errors.
fitrdd "err_c"            rddensity x, c(1.5)
fitrdd "err_p"            rddensity x, p(8)
fitrdd "err_pq"           rddensity x, p(3) q(2)
fitrdd "err_h"            rddensity x, h(-0.2)
fitrdd "err_restricted_h" rddensity x, fitselect(restricted) h(0.3 0.4)
fitrdd "err_restricted_each" rddensity x, fitselect(restricted) bwselect(each)
fitrdd "err_kernel"       rddensity x, kernel(gaussian)
fitrdd "err_vce"          rddensity x, vce(hc0)
fitrdd "err_bino_p"       rddensity x, bino_p(1.2)
fitrdd "err_small_h"      rddensity x, h(0.005)
fitrdd "err_nobs"         rddensity x, c(-0.995)

* A running variable with mass points.
fitrdd "mass"             rddensity xd, all
fitrdd "mass_off"         rddensity xd, nomasspoints all
fitrdd "mass_restricted"  rddensity xd, fitselect(restricted) all
fitrdd "mass_plugin"      rddensity xd, vce(plugin)
fitrdd "mass_h"           rddensity xd, h(0.3 0.25) all
fitrdd "mass_noreg"       rddensity xd, noregularize h(0 0.5)
fitrdd "mass_p1_uni"      rddensity xd, p(1) kernel(uniform) bwselect(each)
fitrdd "mass_bino"        rddensity xd, bino_nstep(10) bino_nw(5)

* rdbwdensity.
fit "bw_default"          rdbwdensity x
fit "bw_p1"               rdbwdensity x, p(1)
fit "bw_p3_epa"           rdbwdensity x, p(3) kernel(epanechnikov)
fit "bw_p5_uni"           rdbwdensity x, p(5) kernel(uniform)
fit "bw_restricted"       rdbwdensity x, fitselect(restricted)
fit "bw_restricted_p3"    rdbwdensity x, fitselect(restricted) p(3) kernel(uniform)
fit "bw_restricted_p1"    rdbwdensity x, fitselect(restricted) p(1)
fit "bw_restricted_p1_epa" rdbwdensity x, fitselect(restricted) p(1) kernel(epanechnikov)
fit "bw_plugin"           rdbwdensity x, vce(plugin)
fit "bw_plugin_restr"     rdbwdensity x, vce(plugin) fitselect(restricted)
fit "bw_c"                rdbwdensity x, c(0.25)
fit "bw_noreg"            rdbwdensity x, noregularize p(1)
fit "bw_nlocalmin"        rdbwdensity x, nlocalmin(600) nuniquemin(0)
fit "bw_single"           rdbwdensity x, precision(single)
fit "bw_mass"             rdbwdensity xd
fit "bw_mass_off"         rdbwdensity xd, nomasspoints
fit "bw_mass_noreg"       rdbwdensity xd, noregularize
fit "bw_mass_restr_plug"  rdbwdensity xd, fitselect(restricted) vce(plugin) kernel(epanechnikov)

* lpdensity at a grid with given bandwidths, and with each selector.
fit "lp_bw03"             lpdensity x, grid(gr) bw(0.3)
fit "lp_q2"               lpdensity x, grid(gr) bw(0.3) q(2)
fit "lp_p1_epa"           lpdensity x, grid(gr) bw(0.25) p(1) kernel(epanechnikov)
fit "lp_v0"               lpdensity x, grid(gr) bw(0.3) v(0)
fit "lp_v2"               lpdensity x, grid(gr) bw(0.4) p(3) v(2)
fit "lp_uni_scale"        lpdensity x, grid(gr) bw(0.3) kernel(uniform) scale(0.5) level(90)
fit "lp_weights"          lpdensity x, grid(gr) bw(0.3) cweights(w) pweights(w)
fit "lp_cweights"         lpdensity x, grid(gr) bw(0.3) cweights(w)
fit "lp_mass"             lpdensity xd, grid(gr) bw(0.3)
fit "lp_mass_off"         lpdensity xd, grid(gr) bw(0.3) nomasspoints
fit "lp_mass_q2"          lpdensity xd, grid(gr) bw(0.35) q(2) kernel(epanechnikov)
fit "lp_defaultgrid"      lpdensity x, bw(0.3)
foreach m in mse-dpi imse-dpi mse-rot imse-rot {
	fit "lp_`m'"          lpdensity x, grid(gr) bwselect(`m')
	fit "lpbw_`m'"        lpbwdensity x, grid(gr) bwselect(`m')
	fit "lpbw_mass_`m'"   lpbwdensity xd, grid(gr) bwselect(`m')
}
fit "lpbw_v0"             lpbwdensity x, grid(gr) v(0)
fit "lpbw_v2_p3"          lpbwdensity x, grid(gr) v(2) p(3) kernel(epanechnikov)
fit "lpbw_v0_rot"         lpbwdensity x, grid(gr) v(0) bwselect(mse-rot)
fit "lpbw_v0_irot"        lpbwdensity x, grid(gr) v(0) bwselect(imse-rot) kernel(uniform)
fit "lpbw_v0_imse"        lpbwdensity x, grid(gr) v(0) bwselect(imse-dpi)
fit "lpbw_uni"            lpbwdensity x, grid(gr) kernel(uniform) bwselect(mse-rot)
fit "lpbw_uni_dpi"        lpbwdensity x, grid(gr) kernel(uniform)
fit "lpbw_epa_imse"       lpbwdensity x, grid(gr) kernel(epanechnikov) bwselect(imse-dpi)
fit "lpbw_nostdvar"       lpbwdensity x, grid(gr) nostdvar
fit "lpbw_noreg"          lpbwdensity x, grid(gr) noregularize p(1)
fit "lpbw_weights"        lpbwdensity x, grid(gr) pweights(w)
fit "lpbw_nomass"         lpbwdensity xd, grid(gr) nomasspoints
fit "lpbw_defaultgrid"    lpbwdensity x
set seed 20261130
fit "lp_ciuniform"        lpdensity x, grid(gr) bw(0.3) ciuniform cisimul(5000)
fit "lp_ciuniform_q2"     lpdensity x, grid(gr) bw(0.3) q(2) ciuniform cisimul(5000)

* The plot.
fitplot "plot"            rddensity x, plot genvars(pl)
fitplot "plot_qs"         rddensity x, plot genvars(pl) plot_grid(qs)
fitplot "plot_n"          rddensity x, plot genvars(pl) plot_n(15 8) plot_range(-0.8 0.9)
fitplot "plot_level"      rddensity x, plot genvars(pl) level(90) kernel(epanechnikov)
fitplot "plot_q2"         rddensity x, plot genvars(pl) p(2) q(2) h(0.3)
fitplot "plot_p1_uni"     rddensity x, plot genvars(pl) p(1) kernel(uniform) bwselect(each)
fitplot "plot_hist_n"     rddensity x, plot genvars(pl) hist_n(12 9) hist_range(-0.6 0.5)
fitplot "plot_hist_width" rddensity x, plot genvars(pl) hist_width(0.05 0.07)
fitplot "plot_hist_both"  rddensity x, plot genvars(pl) hist_n(7) hist_width(0.05)
fitplot "plot_hist_width1" rddensity x, plot genvars(pl) hist_width(0.04)
fitplot "plot_nohist"     rddensity x, plot genvars(pl) nohistogram
fitplot "plot_wide"       rddensity x, plot genvars(pl) h(0.5 0.45)
fitplot "plot_single"     rddensity x, plot genvars(pl) precision(single)
fitplot "plot_mass"       rddensity xd, plot genvars(pl)
fitplot "plot_mass_off"   rddensity xd, plot genvars(pl) nomasspoints plot_grid(qs)
foreach m in mse-dpi imse-rot {
	fitplot "plot_bw_`m'" rddensity x, plot genvars(pl) plot_bwselect(`m')
}
set seed 20261130
fitplot "plot_ciuniform"  rddensity x, plot genvars(pl) plot_ciuniform plot_cisimul(5000)

* A density that jumps at the cutoff, with missing values and mass points.
import delimited using ../fixtures/rddensity_sample.csv, asdouble clear
fitrdd "jump"             rddensity xj, c(50) all
fitrdd "jump_restricted"  rddensity xj, c(50) fitselect(restricted) vce(plugin) all
fitrdd "jump_h"           rddensity xj, c(50) h(8 6) kernel(epanechnikov) all
fitrdd "jump_heaped"      rddensity xh, c(50) all
fitrdd "jump_heaped_off"  rddensity xh, c(50) nomasspoints p(1)
fit "bw_jump"             rdbwdensity xj, c(50)
fit "bw_jump_heaped"      rdbwdensity xh, c(50) p(3)
fitplot "plot_jump"       rddensity xj, c(50) plot genvars(pl)
fitplot "plot_jump_heaped" rddensity xh, c(50) plot genvars(pl) plot_grid(qs) plot_n(12)

file close fix
