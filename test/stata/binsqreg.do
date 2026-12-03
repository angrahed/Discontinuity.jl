* Writes test/fixtures/binsqreg.csv: what qreg and bsqreg (Stata 19) and binsqreg (binsreg 2.2)
* leave in e() on the made-up sample, and the plot data binsqreg's savedata() writes (as
* "sd_<variable>[row 1]", missing values left out), one block of rows per specification.
*
*     cd test/stata && stata-mp -b do binsqreg.do && rm binsqreg.log
*
* The uniform bands' critical values are simulated and the bootstrap draws samples, so those
* specs use nsims(20000) or reps(1000) and the tests compare them within simulation error.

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

* fitplot "spec" binsqreg ..., options: runs binsqreg with savedata() and writes e() and the data.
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
gen gs = cond(g == 1, "b", cond(g == 2, "a", "c"))
gen c = 1 + floor((x + 1) * 5)

* Values of the controls for at().
tempfile atfile
preserve
clear
set obs 1
gen double z1 = 0.3
gen double z2 = 0.6
save `atfile'
restore

file open fix using ../fixtures/binsqreg.csv, write replace
file write fix "spec,name,value" _n

* ---------------------------------------------------------------------------------------
* qreg and bsqreg

fit "qr_med"            qreg y x z1 z2
fit "qr_q25_rob"        qreg y x z1 z2, quantile(0.25) vce(robust)
fit "qr_q90_bof"        qreg y x z1, quantile(0.9) vce(iid, bofinger)
fit "qr_q75_cham"       qreg y x z2, quantile(0.75) vce(robust, chamberlain)
fit "qr_resid"          qreg y x z1, vce(iid, residual)
fit "qr_resid_q3"       qreg y x z1 z3, quantile(0.3) vce(iid, residual bofinger)
fit "qr_kern_iid"       qreg y x z1, vce(iid, kernel)
fit "qr_kern_rob"       qreg y x z1, vce(robust, kernel(epan2))
fit "qr_biweight"       qreg y x z2, quantile(0.6) vce(robust, kernel(biweight))
fit "qr_cosine"         qreg y x z2, quantile(0.4) vce(iid, kernel(cosine) chamberlain)
fit "qr_gaussian"       qreg y x z2, vce(robust, kernel(gaussian) bofinger)
fit "qr_parzen"         qreg y x z2, quantile(0.7) vce(iid, kernel(parzen))
fit "qr_rectangle"      qreg y x z2, vce(robust, kernel(rectangle))
fit "qr_triangle"       qreg y x z2, quantile(0.2) vce(iid, kernel(triangle))
fit "qr_fw"             qreg y x z1 [fw=fw], vce(robust)
fit "qr_fw_iid"         qreg y x z1 [fw=fw], quantile(0.35)
fit "qr_fw_resid"       qreg y x z1 [fw=fw], vce(iid, residual)
fit "qr_fw_kern"        qreg y x z1 [fw=fw], quantile(0.8) vce(iid, kernel(gaussian))
fit "qr_pw"             qreg y x z1 [pw=w]
fit "qr_pw_kern"        qreg y x z2 [pw=w], quantile(0.3) vce(robust, kernel)
fit "qr_mass"           qreg yd xd, quantile(0.4) vce(robust)
fit "qr_dummies"        qreg y ibn.c, quantile(0.37) vce(robust)
fit "qr_dummies_med"    qreg y ibn.c, vce(robust)
fit "qr_binary"         qreg t x z1, vce(robust)
set seed 12345
fit "qr_boot"           bsqreg y x z1, quantile(0.3) reps(1000)

* ---------------------------------------------------------------------------------------
* binsqreg

fitplot "bq_default"      binsqreg y x,
fitplot "bq_q25_all"      binsqreg y x, quantile(0.25) line(T) ci(T) cb(T) polyreg(2) linegrid(5) cbgrid(5) polyreggrid(5) nsims(20000) simsseed(1)
fitplot "bq_user"         binsqreg y x, quantile(0.6) dots(1 1) line(1 1) ci(2 2) cb(2 2) nbins(10) linegrid(4) cbgrid(4) nsims(20000) simsseed(2)
fitplot "bq_w"            binsqreg y x z1 z2, dots(0 0) ci(1 1) cb(1 1) polyreg(2) polyregcigrid(3) polyreggrid(3) nbins(15) cbgrid(3) nsims(20000) simsseed(3)
fitplot "bq_w_median"     binsqreg y x z1 z2, quantile(0.75) at(median) line(T) ci(T) linegrid(3)
fitplot "bq_w_zero"       binsqreg y x z1, at(0) dots(1 1) ci(2 2) nbins(12)
fitplot "bq_w_user"       binsqreg y x z1 z2, at(`atfile') dots(1 1) line(1 1) ci(2 1) nbins(9) linegrid(3)
fitplot "bq_by"           binsqreg y x, by(g) line(T) ci(T) linegrid(3)
fitplot "bq_by_w"         binsqreg y x z1, by(g) dots(1 1) cb(2 2) nbins(8) cbgrid(3) nsims(20000) simsseed(4)
fitplot "bq_by_same"      binsqreg y x, by(g) samebinsby ci(T) polyreg(1) polyreggrid(3)
fitplot "bq_by_string"    binsqreg y x, by(gs) quantile(0.3) ci(1 1) nbins(7)
fitplot "bq_es"           binsqreg y x, binspos(es) ci(T) line(T) linegrid(3)
fitplot "bq_userknots"    binsqreg y x, binspos(-0.5 0 0.5) ci(1 1) line(1 1) linegrid(3)
fitplot "bq_deriv1"       binsqreg y x, deriv(1) dots(2 2) line(2 2) ci(3 3) cb(3 3) nbins(8) linegrid(3) cbgrid(3) nsims(20000) simsseed(5)
fitplot "bq_deriv1_sel"   binsqreg y x z1, deriv(1) dots(2 1) polyreg(3) polyregcigrid(2) polyreggrid(3)
fitplot "bq_iid"          binsqreg y x, vce(iid) dots(1 1) ci(2 2) nbins(10)
fitplot "bq_iid_bof"      binsqreg y x z1, vce(iid, bofinger) quantile(0.2) dots(1 1) ci(1 1) nbins(8)
fitplot "bq_iid_sel"      binsqreg y x, vce(iid) ci(T)
fitplot "bq_iid_massoff"  binsqreg y x, vce(iid) masspoints(off) ci(T)
fit     "bq_iid_massoff_sel" binsregselect y x, vce(ols) masspoints(off) bins(0 0)
local J = e(nbinsdpi)
fitplot "bq_iid_massoff_J" binsqreg y x, vce(iid) masspoints(off) ci(1 1) nbins(`J')
fitplot "bq_resid"        binsqreg y x, vce(iid, residual) quantile(0.4) dots(1 1) ci(1 1) nbins(10)
fitplot "bq_kernel"       binsqreg y x z1, vce(robust, kernel(epan2) chamberlain) dots(1 1) ci(2 2) nbins(8)
fitplot "bq_kernel_iid"   binsqreg y x, vce(iid, kernel(gaussian)) quantile(0.45) dots(0 0) ci(0 0) nbins(10)
fitplot "bq_fw"           binsqreg y x [fw=fw], ci(T) line(T) linegrid(3)
fitplot "bq_fw_iid"       binsqreg y x z1 [fw=fw], vce(iid) dots(1 1) ci(1 1) nbins(8)
fitplot "bq_pw"           binsqreg y x [pw=w], quantile(0.25) dots(1 1) ci(2 2) nbins(10)
fitplot "bq_pw_p0"        binsqreg y x [pw=w], quantile(0.9) dots(0 0) line(0 0) nbins(6) linegrid(3)
fitplot "bq_pw_sel"       binsqreg y x z1 [pw=w], ci(T)
fitplot "bq_q333_fw"      binsqreg y x [fw=fw], quantile(0.333) dots(0 0) nbins(5)
fitplot "bq_boot"         binsqreg y x, vce(boot, reps(1000)) dots(1 1) ci(2 2) polyreg(1) polyregcigrid(2) polyreggrid(2) nbins(8) simsseed(7)
fitplot "bq_rot"          binsqreg y x, binsmethod(rot) ci(T)
fitplot "bq_nbinsrot"     binsqreg y x, binsmethod(rot) nbinsrot(10) line(T) linegrid(3)
fitplot "bq_mass"         binsqreg yd xd, ci(T) line(T) linegrid(3)
fitplot "bq_fewobs_mass"  binsqreg yd xd z1, nbins(40) ci(T)
fitplot "bq_veryfew"      binsqreg yd xd z1, masspoints(veryfew) ci(T) polyreg(1) polyreggrid(2)
fitplot "bq_massoff"      binsqreg y x, masspoints(off) ci(T)
fitplot "bq_es_massoff"   binsqreg y x, masspoints(off) binspos(es) quantile(0.35) nbins(8) line(0 0) linegrid(2)
fitplot "bq_asyvar"       binsqreg y x z1, asyvar(on) dots(0 0) ci(1 1) cb(1 1) nbins(10) cbgrid(3) nsims(20000) simsseed(8)
fitplot "bq_dotsgrid"     binsqreg y x, dotsgrid(mean 3) cigrid(2) ci(1 1) nbins(8)
fitplot "bq_pselect"      binsqreg y x, pselect(0 1 2) nbins(10) ci(T) line(T) linegrid(3)
fitplot "bq_cluster"      binsqreg y x, vce(cluster cl) ci(T)
fitplot "bq_q10"          binsqreg y x z2, quantile(0.1) dots(2 2) line(2 2) ci(3 3) nbins(5) linegrid(3)
fitplot "bq_level90"      binsqreg y x, level(90) ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(9)
fitplot "bq_p0_ci"        binsqreg y x, dots(0 0) ci(0 0) nbins(10)
fitplot "bq_polyreg0"     binsqreg y x z1, polyreg(0) polyregcigrid(2) polyreggrid(2) dots(1 1) nbins(8)

file close fix
