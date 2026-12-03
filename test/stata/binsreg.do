* Writes test/fixtures/binsreg.csv: what binsregselect, binsreg, binstest and binspwc (binsreg
* 2.2) leave in e() on the made-up sample, and the plot data binsreg's savedata() writes (as
* "sd_<variable>[row 1]", missing values left out), one block of rows per specification.
*
*     cd test/stata && stata-mp -b do binsreg.do && rm binsreg.log
*
* The uniform bands' critical values and the tests' p-values are simulated, so those specs
* use nsims(20000) and the tests compare them within simulation error.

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
gen gs = cond(g == 1, "b", cond(g == 2, "a", "c"))

* Values of the controls for at(), and fitted values for binstest's testmodelparfit().
tempfile atfile parfit
preserve
clear
set obs 1
gen double z1 = 0.3
gen double z2 = 0.6
save `atfile'
clear
set obs 41
gen double x = -1 + (_n - 1) / 20
gen double binsreg_fit1 = 0.5 + 0.8 * x
gen double binsreg_fit2 = 0.5 + 0.8 * x - 0.3 * x^2 + 0.4 * (x >= 0)
save `parfit'
restore

file open fix using ../fixtures/binsreg.csv, write replace
file write fix "spec,name,value" _n

* ---------------------------------------------------------------------------------------
* binsregselect

fit "sel_default"       binsregselect y x
fit "sel_w"             binsregselect y x z1 z2
fit "sel_p1"            binsregselect y x, bins(1 1)
fit "sel_p2s1_w"        binsregselect y x z1 z2 z3, bins(2 1)
fit "sel_p3"            binsregselect y x, bins(3 3)
fit "sel_p1s0"          binsregselect y x, bins(1 0)
fit "sel_rot"           binsregselect y x, binsmethod(rot)
fit "sel_rot_p2"        binsregselect y x z1, binsmethod(rot) bins(2 2)
fit "sel_es"            binsregselect y x, binspos(es)
fit "sel_es_p1"         binsregselect y x z1, binspos(es) bins(1 1)
fit "sel_deriv1"        binsregselect y x, deriv(1) bins(2 2)
fit "sel_deriv1_p3"     binsregselect y x z1, deriv(1) bins(3 2)
fit "sel_deriv2_es"     binsregselect y x, deriv(2) bins(3 3) binspos(es)
fit "sel_aw"            binsregselect y x [aw=w]
fit "sel_aw_p1"         binsregselect y x z1 [aw=w], bins(1 1)
fit "sel_pw"            binsregselect y x [pw=w], bins(1 1)
fit "sel_fw"            binsregselect y x [fw=fw]
fit "sel_fw_p2"         binsregselect y x z2 [fw=fw], bins(2 2) masspoints(off)
fit "sel_cluster"       binsregselect y x, vce(cluster cl)
fit "sel_cluster_off"   binsregselect y x z1, vce(cluster cl) masspoints(off) bins(1 1)
fit "sel_massoff"       binsregselect y x, masspoints(off)
fit "sel_massoff_p2"    binsregselect y x z1 z2, masspoints(off) bins(2 2)
fit "sel_noadjust"      binsregselect y x, masspoints(noadjust) bins(1 1)
fit "sel_nolocal"       binsregselect y x, masspoints(nolocalcheck)
fit "sel_veryfew"       binsregselect yd xd, masspoints(veryfew)
fit "sel_hc2"           binsregselect y x, vce(hc2) masspoints(off) bins(1 1)
fit "sel_hc3"           binsregselect y x z1, vce(hc3) masspoints(off)
fit "sel_ols"           binsregselect y x, vce(ols) masspoints(off) bins(2 1)
fit "sel_pselect"       binsregselect y x, pselect(0 1 2) nbins(10)
fit "sel_psselect"      binsregselect y x z1, pselect(1 2 3) sselect(0 1 2) nbins(8)
fit "sel_sselect"       binsregselect y x, sselect(0 1) nbins(12)
fit "sel_nbinslist"     binsregselect y x, nbins(5 10 20 40)
fit "sel_nbinsrot"      binsregselect y x, nbinsrot(8)
fit "sel_useeffn"       binsregselect y x, useeffn(500)
fit "sel_randcut1"      binsregselect y x, randcut(1)
fit "sel_dfcheck"       binsregselect y x, dfcheck(20 1480)
fit "sel_fw_cluster"    binsregselect y x [fw=fw], vce(cluster cl) bins(1 1)
fit "sel_pw_cluster"    binsregselect y x z1 [pw=w], vce(cluster cl)
fit "sel_mass"          binsregselect yd xd
fit "sel_mass_p1"       binsregselect yd xd, bins(1 1)
fit "sel_mass_cluster"  binsregselect yd xd, vce(cluster cl)
fit "sel_rot_pselect"   binsregselect y x, binsmethod(rot) pselect(0 1 2) nbins(10)
fit "sel_pselect_deriv" binsregselect y x z1, deriv(1) pselect(1 2 3) nbins(8)
fit "sel_pselect_aw"    binsregselect y x [aw=w], pselect(0 1) nbins(10)
fit "sel_pselect_noupd" binsregselect y x, pselect(0 1) nbins(36)
fit "sel_rot_es_aw"     binsregselect y x z1 [aw=w], binsmethod(rot) binspos(es) bins(1 1)
fit "sel_norotnorm_aw"  binsregselect y x [aw=w], norotnorm
fit "sel_norotnorm_d1"  binsregselect y x, deriv(1) bins(2 2) norotnorm binspos(es)
fit "sel_norotnorm"     binsregselect y x, norotnorm
fit "sel_numdist"       binsregselect y x, numdist(300) bins(1 1)
fit "sel_nbinsT"        binsregselect y x, nbins(T) bins(2 2) vce(cluster cl)
tempfile grid
fit "sel_savegrid"      binsregselect y x z1, bins(1 1) simsgrid(5) savegrid(`grid') replace
plotdata "sel_savegrid" `"`grid'"'

* ---------------------------------------------------------------------------------------
* binsreg

fitplot "br_default"      binsreg y x,
fitplot "br_all"          binsreg y x, line(T) ci(T) cb(T) polyreg(2) linegrid(5) cbgrid(5) polyreggrid(5) nsims(20000) simsseed(1)
fitplot "br_user"         binsreg y x, dots(1 1) line(1 1) ci(2 2) cb(2 2) nbins(10) linegrid(4) cbgrid(4) nsims(20000) simsseed(1)
fitplot "br_w"            binsreg y x z1 z2, dots(0 0) ci(1 1) cb(1 1) polyreg(2) polyregcigrid(3) polyreggrid(3) nbins(15) cbgrid(3) nsims(20000) simsseed(2)
fitplot "br_w_median"     binsreg y x z1 z2, at(median) line(T) ci(T) linegrid(3)
fitplot "br_w_zero"       binsreg y x z1, at(0) dots(1 1) ci(2 2) nbins(12)
fitplot "br_w_user"       binsreg y x z1 z2, at(`atfile') dots(1 1) line(1 1) ci(2 1) nbins(9) linegrid(3)
fitplot "br_by"           binsreg y x, by(g) line(T) ci(T) linegrid(3)
fitplot "br_by_w"         binsreg y x z1, by(g) dots(1 1) cb(2 2) nbins(8) cbgrid(3) nsims(20000) simsseed(3)
fitplot "br_by_same"      binsreg y x, by(g) samebinsby ci(T) polyreg(1) polyreggrid(3)
fitplot "br_by_samena"    binsreg y x, by(g) samebinsby nbins(10) dots(1 1) line(1 1) linegrid(3)
fitplot "br_by_string"    binsreg y x, by(gs) ci(1 1) nbins(7)
fitplot "br_es"           binsreg y x, binspos(es) ci(T) line(T) linegrid(3)
fitplot "br_es_user"      binsreg y x, binspos(es) nbins(9) dots(2 1) ci(3 3)
fitplot "br_userknots"    binsreg y x, binspos(-0.5 0 0.5) ci(1 1) line(1 1) linegrid(3)
fitplot "br_deriv1"       binsreg y x, deriv(1) dots(2 2) line(2 2) ci(3 3) cb(3 3) nbins(8) linegrid(3) cbgrid(3) nsims(20000) simsseed(4)
fitplot "br_deriv1_sel"   binsreg y x z1, deriv(1) dots(2 1) polyreg(3) polyregcigrid(2) polyreggrid(3)
fitplot "br_aw"           binsreg y x [aw=w], ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(5)
fitplot "br_aw_w"         binsreg y x z1 [aw=w], dots(1 1) ci(2 2) nbins(10) polyreg(2) polyregcigrid(2) polyreggrid(2)
fitplot "br_pw"           binsreg y x [pw=w], dots(1 1) ci(2 2) nbins(10)
fitplot "br_fw"           binsreg y x [fw=fw], ci(T) line(T) linegrid(3)
fitplot "br_cluster"      binsreg y x, vce(cluster cl) ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(6)
fitplot "br_cluster_w"    binsreg y x z2, vce(cluster cl) dots(1 1) ci(1 1) nbins(10)
fitplot "br_hc2"          binsreg y x, vce(hc2) dots(1 1) ci(1 1) nbins(10)
fitplot "br_hc3"          binsreg y x z1, vce(hc3) dots(0 0) ci(1 1) nbins(10)
fitplot "br_ols"          binsreg y x, vce(ols) ci(T)
fitplot "br_dotsgrid"     binsreg y x, dotsgrid(mean 3) cigrid(2) ci(1 1) nbins(8)
fitplot "br_dotsgrid5"    binsreg y x z1, dotsgrid(5) dots(1 0) cigrid(mean 1) ci(2 0) nbins(6)
fitplot "br_asyvar"       binsreg y x z1, asyvar(on) dots(0 0) ci(1 1) cb(1 1) nbins(10) cbgrid(3) nsims(20000) simsseed(7)
fitplot "br_asyvar_p0"    binsreg y x z1, asyvar(on) dots(0 0) ci(0 0) nbins(10) cigrid(mean 2)
fitplot "br_p0_ci"        binsreg y x z1, dots(0 0) ci(0 0) cb(0 0) nbins(10) cigrid(2) cbgrid(2) nsims(20000) simsseed(8)
fitplot "br_pselect"      binsreg y x, pselect(0 1 2) nbins(10) ci(T) line(T) linegrid(3)
fitplot "br_rot"          binsreg y x, binsmethod(rot) ci(T)
fitplot "br_nbinsrot"     binsreg y x, binsmethod(rot) nbinsrot(10) line(T) linegrid(3)
fitplot "br_nbinslist"    binsreg y x, nbins(5 10 20) ci(T)
fitplot "br_mass"         binsreg yd xd, ci(T) line(T) linegrid(3)
fitplot "br_veryfew"      binsreg yd xd, masspoints(veryfew) ci(T) polyreg(1) polyreggrid(2)
fitplot "br_fewobs_mass"  binsreg yd xd, nbins(40) ci(T)
fitplot "br_fewobs_clu"   binsreg y x z1, nbins(40) vce(cluster cl) ci(T)
fitplot "br_massoff"      binsreg y x, masspoints(off) ci(T)
fitplot "br_noadjust"     binsreg y x, masspoints(noadjust) ci(T)
fitplot "br_nolocal"      binsreg y x, masspoints(nolocalcheck) ci(T)
fitplot "br_level90"      binsreg y x, level(90) ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(9)
fitplot "br_by_P"         binsreg y x, by(g) pselect(0 1) nbins(10)
fitplot "br_dotsF"        binsreg y x, dots(F) line(1 1) ci(2 2) nbins(10) linegrid(3)
fitplot "br_line_s0"      binsreg y x, dots(1 0) line(1 0) cb(2 0) nbins(6) linegrid(2) cbgrid(2) nsims(20000) simsseed(10)
fitplot "br_aw_median"    binsreg y x z1 [aw=w], at(median) dots(1 1) ci(1 1) nbins(8)
fitplot "br_aw_hc2"       binsreg y x [aw=w], vce(hc2) dots(1 1) ci(1 1) nbins(8)
fitplot "br_aw_hc3"       binsreg y x z1 [aw=w], vce(hc3) dots(0 0) ci(1 1) nbins(8)
fitplot "br_aw_ols"       binsreg y x [aw=w], vce(ols) dots(1 1) ci(1 1) nbins(8)
fitplot "br_fw_cluster"   binsreg y x [fw=fw], vce(cluster cl) dots(1 1) ci(1 1) nbins(8)
fitplot "br_fw_ols"       binsreg y x z1 [fw=fw], vce(ols) dots(1 1) ci(1 1) nbins(8)
fitplot "br_fw_hc2"       binsreg y x [fw=fw], vce(hc2) dots(1 1) ci(1 1) nbins(8)
fitplot "br_pw_cluster"   binsreg y x z2 [pw=w], vce(cluster cl) dots(1 1) ci(1 1) nbins(8)
fitplot "br_dfcheck"      binsreg y x, dfcheck(20 1486) nbins(10) ci(2 2) line(1 1) linegrid(2)
fitplot "br_ci_changed"   binsreg y x, ci(0 0) cb(0 0) cbgrid(2) nsims(20000) simsseed(11)
fitplot "br_dotsT"        binsreg y x, dots(T) line(T) nbins(T) linegrid(2)
fitplot "br_dots21_sel"   binsreg y x, dots(2 1) line(T) ci(T) cb(T) linegrid(2) cbgrid(2) nsims(20000) simsseed(12)
fitplot "br_P_rot"        binsreg y x, binsmethod(rot) pselect(0 1 2) nbins(10) ci(T) cb(1 1) cbgrid(2) nsims(20000) simsseed(13)
fitplot "br_P_ci_user"    binsreg y x z1, pselect(1 2) sselect(0 1) nbins(10) ci(1 1) line(T) linegrid(2)
fitplot "br_P_same"       binsreg y x, by(g) samebinsby pselect(0 1) nbins(10) ci(T)
fitplot "br_by_es"        binsreg y x, by(g) binspos(es) line(T) linegrid(2)
fitplot "br_by_cluster"   binsreg y x z1, by(g) vce(cluster cl) ci(T)
fitplot "br_by_same_es"   binsreg y x, by(g) samebinsby binspos(es) dots(1 1) nbins(8) ci(2 2)
fitplot "br_by_userknots" binsreg y x, by(g) binspos(-0.5 0 0.5) ci(1 1)
fitplot "br_by_aw"        binsreg y x z1 [aw=w], by(g) dots(1 1) ci(2 2) nbins(6) polyreg(2) polyregcigrid(2) polyreggrid(2)
fitplot "br_deriv_mask"   binsreg y x, deriv(1) dots(1 1) line(1 1) cb(1 1) nbins(8) linegrid(2) cbgrid(2) nsims(20000) simsseed(14)
fitplot "br_deriv2"       binsreg y x z1, deriv(2) dots(2 2) line(3 2) ci(3 3) nbins(6) linegrid(2)
fitplot "br_asyvar_deriv" binsreg y x z1, asyvar(on) deriv(1) dots(1 1) ci(2 2) cb(2 2) nbins(8) cbgrid(2) nsims(20000) simsseed(15)
fitplot "br_polyreg0"     binsreg y x z1, polyreg(0) polyregcigrid(2) polyreggrid(2) dots(1 1) nbins(8)
fitplot "br_dotsgrid0"    binsreg y x, dotsgrid(0) line(1 1) ci(1 1) nbins(8) linegrid(2)
fitplot "br_mass_by"      binsreg yd xd, by(g) line(T) linegrid(2)
fitplot "br_veryfew_w"    binsreg yd xd z1, masspoints(veryfew) ci(T)
fitplot "br_nbinsrot_dpi" binsreg y x, nbinsrot(10) ci(T)
fitplot "br_level99_es"   binsreg y x z2, level(99) binspos(es) nbins(12) ci(1 1) cb(1 1) cbgrid(2) nsims(20000) simsseed(16)
fitplot "br_hc3_cb"       binsreg y x, vce(hc3) dots(1 1) cb(2 2) nbins(8) cbgrid(2) nsims(20000) simsseed(17)

* ---------------------------------------------------------------------------------------
* binstest

fit "bt_shape"      binstest y x, testshapel(0.5 1) testshaper(-1) testshape2(0.5) nsims(20000) simsseed(1)
fit "bt_poly"       binstest y x, testmodelpoly(1) nsims(20000) simsseed(2)
fit "bt_poly_w"     binstest y x z1, testmodelpoly(2) testshape2(0) nbins(10) testshape(2 2) testmodel(2 2) nsims(20000) simsseed(3)
fit "bt_deriv1"     binstest y x, deriv(1) testshapel(0) testmodelpoly(2) bins(1 1) nsims(20000) simsseed(4)
fit "bt_lp2"        binstest y x, lp(2) testshape2(0.5) testmodelpoly(1) nsims(20000) simsseed(5)
fit "bt_cluster"    binstest y x, vce(cluster cl) testmodelpoly(1) testshape2(1) nsims(20000) simsseed(6)
fit "bt_aw"         binstest y x [aw=w], testshape2(0.5) testmodelpoly(1) nsims(20000) simsseed(7)
fit "bt_pselect"    binstest y x, pselect(0 1 2) nbins(10) testmodelpoly(1) nsims(20000) simsseed(8)
fit "bt_parfit"     binstest y x, testmodelparfit(`parfit') nbins(10) testmodel(2 2) nsims(20000) simsseed(9)
fit "bt_es"         binstest y x, binspos(es) testshape2(0) nsims(20000) simsseed(10)
fit "bt_userknots"  binstest y x z2, binspos(-0.5 0 0.5) testshaper(0) testmodelpoly(1) nsims(20000) simsseed(11)
fit "bt_rot"        binstest y x, binsmethod(rot) testshapel(2) nsims(20000) simsseed(12)
fit "bt_testshapeT" binstest y x, testshape(T) testshapel(0) testmodelpoly(1) nbins(10) nsims(20000) simsseed(13)
fit "bt_asyvar"     binstest y x z1, asyvar(on) testshape2(0.5) testmodelpoly(1) nsims(20000) simsseed(14)
fit "bt_at0"        binstest y x z1, at(0) testshape2(0) testshapel(1) nsims(20000) simsseed(15)
fit "bt_median_aw"  binstest y x z1 [aw=w], at(median) testshape2(0.5) nsims(20000) simsseed(16)
fit "bt_rot_P"      binstest y x, binsmethod(rot) pselect(0 1) nbins(10) testmodelpoly(1) nsims(20000) simsseed(17)
fit "bt_nbinslist"  binstest y x, nbins(5 10 20) testshape2(0.5) nsims(20000) simsseed(18)
fit "bt_deriv_w"    binstest y x z1, deriv(1) testshape2(0) testmodelpoly(1) bins(1 1) nsims(20000) simsseed(19)
fit "bt_bins21"     binstest y x, bins(2 1) testmodelpoly(2) testshaper(0) nsims(20000) simsseed(20)
fit "bt_massoff"    binstest y x, masspoints(off) testshape2(0.5) nsims(20000) simsseed(21)
fit "bt_mass"       binstest yd xd, testmodelpoly(1) testshape2(0.5) nsims(20000) simsseed(22)
fit "bt_hc2"        binstest y x, vce(hc2) nbins(10) testshape2(0.5) testmodelpoly(1) nsims(20000) simsseed(23)
fit "bt_fw"         binstest y x [fw=fw], testmodelpoly(1) testshape2(0.5) nsims(20000) simsseed(24)
fit "bt_pw"         binstest y x z2 [pw=w], testshape2(0.5) nsims(20000) simsseed(25)
fit "bt_fewobs"     binstest y x, dfcheck(20 1490) nbins(10) testshape2(0) testmodelpoly(1) nsims(2000) simsseed(26)
fit "bt_lp1"        binstest y x, lp(1) testshape2(0.5) testmodelpoly(0) nsims(20000) simsseed(27)
fit "bt_parfit_d1"  binstest y x, deriv(1) testmodelparfit(`parfit') nbins(8) testmodel(2 2) nsims(20000) simsseed(28)

* ---------------------------------------------------------------------------------------
* binspwc

fit "pwc_default"   binspwc y x, by(g) nsims(20000) simsseed(1)
fit "pwc_w"         binspwc y x z1, by(g) pwc(2 2) bynbins(8) nsims(20000) simsseed(2)
fit "pwc_l"         binspwc y x, by(g) testtype(l) bynbins(6) pwc(1 1) nsims(20000) simsseed(3)
fit "pwc_r"         binspwc y x, by(g) testtype(r) bynbins(6) pwc(1 1) nsims(20000) simsseed(4)
fit "pwc_lp2"       binspwc y x, by(g) lp(2) bynbins(6) pwc(1 1) nsims(20000) simsseed(5)
fit "pwc_lp3"       binspwc y x, by(g) lp(3) bynbins(6) pwc(1 1) nsims(20000) simsseed(5)
fit "pwc_same"      binspwc y x, by(g) samebinsby nsims(20000) simsseed(6)
fit "pwc_deriv1"    binspwc y x, by(g) deriv(1) pwc(2 2) bynbins(6) nsims(20000) simsseed(7)
fit "pwc_cluster"   binspwc y x, by(g) vce(cluster cl) nsims(20000) simsseed(8)
fit "pwc_aw"        binspwc y x [aw=w], by(g) nsims(20000) simsseed(9)
fit "pwc_bynbins"   binspwc y x, by(g) bynbins(5 6 7) pwc(1 1) nsims(20000) simsseed(10)
fit "pwc_es"        binspwc y x, by(g) binspos(es) nsims(20000) simsseed(11)
fit "pwc_string"    binspwc y x, by(gs) bynbins(6) pwc(1 1) nsims(20000) simsseed(12)
fit "pwc_asyvar"    binspwc y x z1, by(g) asyvar(on) bynbins(6) pwc(1 1) nsims(20000) simsseed(13)
fit "pwc_median"    binspwc y x z1, by(g) at(median) bynbins(6) pwc(2 2) nsims(20000) simsseed(14)
fit "pwc_P"         binspwc y x, by(g) pselect(0 1) bynbins(8) nsims(20000) simsseed(15)
fit "pwc_P_same"    binspwc y x, by(g) samebinsby pselect(0 1) bynbins(8) nsims(20000) simsseed(16)
fit "pwc_bins"      binspwc y x, by(g) bins(1 1) nsims(20000) simsseed(17)
fit "pwc_userknots" binspwc y x, by(g) binspos(-0.5 0 0.5) pwc(1 1) nsims(20000) simsseed(18)
fit "pwc_massoff"   binspwc y x, by(g) masspoints(off) nsims(20000) simsseed(19)
fit "pwc_fw"        binspwc y x [fw=fw], by(g) bynbins(6) pwc(1 1) nsims(20000) simsseed(20)
fit "pwc_rot"       binspwc y x, by(g) binsmethod(rot) nsims(20000) simsseed(21)
fit "pwc_deriv_w"   binspwc y x z1, by(g) deriv(1) pwc(2 2) bynbins(6) nsims(20000) simsseed(22)
fit "pwc_mass"      binspwc yd xd, by(g) bynbins(6) pwc(1 1) nsims(20000) simsseed(23)
fit "pwc_same_es"   binspwc y x, by(g) samebinsby binspos(es) bynbins(8) pwc(1 1) nsims(20000) simsseed(24)
fit "pwc_hc2"       binspwc y x, by(g) vce(hc2) bynbins(6) pwc(1 1) nsims(20000) simsseed(25)

file close fix
