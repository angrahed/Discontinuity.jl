* Writes test/fixtures/binsreg_absorb.csv: binsregselect, binsreg, binstest and binspwc (binsreg
* 2.2) with absorb(), which runs reghdfe 6.13.1 in place of regress, on the made-up sample.
*
*     cd test/stata && stata-mp -b do binsreg_absorb.do && rm binsreg_absorb.log
*
* Absorbed variables: g (3 groups), fe2 (7 levels), fe3 (5 levels and 30 singletons, which
* reghdfe drops), cl (60 clusters, missing in a few rows, which reghdfe drops). Simulated
* critical values and p-values use nsims(20000).

version 16
clear all
set more off
do common.do

* plotdata "spec" file: writes every non-missing value of every numeric variable of a saved
* dataset.
capture program drop plotdata
program define plotdata
	args spec file
	preserve
	use `"`file'"', clear
	foreach v of varlist _all {
		capture confirm numeric variable `v'
		if _rc continue
		forvalues i = 1/`=_N' {
			if !missing(`v'[`i']) file write fix `"`spec'"' ",sd_`v'[`i' 1]," %24.17g (`v'[`i']) _n
		}
	}
	restore
end

* fitplot "spec" binsreg ..., options: runs binsreg with savedata() and writes e() and the data.
capture program drop fitplot
program define fitplot
	gettoken spec 0 : 0
	tempfile sd
	fit `"`spec'"' `0' noplot savedata(`sd') replace
	capture confirm file `"`sd'.dta"'
	if !_rc plotdata `"`spec'"' `"`sd'.dta"'
	else {
		capture confirm file `"`sd'"'
		if !_rc plotdata `"`spec'"' `"`sd'"'
	}
end

import delimited using ../fixtures/sample.csv, asdouble clear
gen fw = 1 + mod(id, 3)
gen fe2 = 1 + mod(id, 7)
gen fe3 = cond(mod(id, 50) == 0, 100 + id, mod(id, 5))

file open fix using ../fixtures/binsreg_absorb.csv, write replace
file write fix "spec,name,value" _n

* binsregselect
fit "hsel_g"            binsregselect y x, absorb(g)
fit "hsel_cl"           binsregselect y x, absorb(cl)
fit "hsel_rot"          binsregselect y x z1, absorb(g) binsmethod(rot)
fit "hsel_p2"           binsregselect y x z1 z2, absorb(g) bins(2 2)
fit "hsel_two"          binsregselect y x, absorb(g fe2)
fit "hsel_single"       binsregselect y x, absorb(fe3) bins(1 1)
fit "hsel_aw"           binsregselect y x [aw=w], absorb(g)
fit "hsel_fw"           binsregselect y x [fw=fw], absorb(g) bins(1 1)
fit "hsel_cluster"      binsregselect y x, absorb(g) vce(cluster cl)
fit "hsel_deriv"        binsregselect y x, absorb(g) deriv(1) bins(2 2)
fit "hsel_mass"         binsregselect yd xd, absorb(g)
fit "hsel_es"           binsregselect y x, absorb(fe2) binspos(es)

* binsreg
fitplot "hbr_g"         binsreg y x, absorb(g) line(3 3) ci(3 3) nbins(10) linegrid(4)
fitplot "hbr_sel"       binsreg y x, absorb(g) ci(1 1)
fitplot "hbr_w"         binsreg y x z1 z2, absorb(g) dots(1 1) ci(2 2) nbins(8)
fitplot "hbr_cluster"   binsreg y x, absorb(g) vce(cluster cl) ci(1 1) nbins(8)
fitplot "hbr_nested"    binsreg y x, absorb(cl) vce(cluster cl) dots(1 1) ci(2 2) nbins(8)
fitplot "hbr_two"       binsreg y x, absorb(g fe2) line(2 2) ci(2 2) nbins(6) linegrid(4)
fitplot "hbr_single"    binsreg y x, absorb(fe3) dots(1 1) ci(1 1) nbins(8)
fitplot "hbr_clfe"      binsreg y x z1, absorb(cl) ci(1 1) nbins(8)
fitplot "hbr_aw"        binsreg y x [aw=w], absorb(g) ci(1 1) nbins(8)
fitplot "hbr_fw"        binsreg y x [fw=fw], absorb(g) ci(1 1) nbins(8)
fitplot "hbr_pw"        binsreg y x [pw=w], absorb(g) ci(1 1) nbins(8)
fitplot "hbr_unadj"     binsreg y x, absorb(g) ci(1 1) nbins(8) vce(unadjusted)
fitplot "hbr_poly"      binsreg y x z1, absorb(g) polyreg(3) polyregcigrid(5) polyreggrid(5) nbins(8)
fitplot "hbr_avar"      binsreg y x z1, absorb(g) ci(2 2) asyvar(on) nbins(8)
fitplot "hbr_p0"        binsreg y x z1, absorb(g) dots(0 0) ci(0 0) nbins(8)
fitplot "hbr_p0avar"    binsreg y x, absorb(g) dots(0 0) ci(0 0) asyvar(on) nbins(8)
fitplot "hbr_by"        binsreg y x, absorb(fe2) by(g) line(1 1) ci(1 1) nbins(6) linegrid(3)
fitplot "hbr_deriv"     binsreg y x z1, absorb(g) deriv(1) dots(2 2) ci(3 3) nbins(8)
fitplot "hbr_cb"        binsreg y x, absorb(g) cb(2 2) nbins(8) cbgrid(4) nsims(20000) simsseed(1)
fitplot "hbr_cb_deriv"  binsreg y x, absorb(g) deriv(1) dots(2 2) cb(3 3) nbins(8) cbgrid(4) nsims(20000) simsseed(2)
fitplot "hbr_fewobs"    binsreg yd xd, absorb(g) masspoints(veryfew) ci(T)

* binstest and binspwc
fit "htest"             binstest y x z1, absorb(g) testshape2(0) testshapel(1) testmodelpoly(1) nbins(8) nsims(20000) simsseed(1)
fit "htest_deriv"       binstest y x, absorb(g) deriv(1) testshaper(0) testshape(3 3) nbins(8) nsims(20000) simsseed(2)
fit "hpwc"              binspwc y x, by(g) absorb(fe2) bynbins(6) nsims(20000) simsseed(1)
fit "hpwc_deriv"        binspwc y x z1, by(g) absorb(fe2) deriv(1) pwc(2 2) bynbins(6) nsims(20000) simsseed(2)

file close fix
