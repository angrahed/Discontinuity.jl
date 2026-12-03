* Writes test/fixtures/rdrobust.csv: what rdrobust and rdbwselect (11.1.1) leave in e() on
* the made-up sample, one block of rows for each specification below.
*
*     cd test/stata && stata-mp -b do rdrobust.do && rm rdrobust.log

version 16
clear all
set more off
do common.do

import delimited using ../fixtures/sample.csv, asdouble clear
file open fix using ../fixtures/rdrobust.csv, write replace
file write fix "spec,name,value" _n

* Bandwidth selectors, kernels and orders.
fit "default"        rdrobust y x
fit "p2"             rdrobust y x, p(2)
fit "p0"             rdrobust y x, p(0)
fit "p2q4"           rdrobust y x, p(2) q(4)
fit "epa"            rdrobust y x, kernel(epa)
fit "uni"            rdrobust y x, kernel(uniform)
foreach bw in mserd msetwo msesum msecomb1 msecomb2 cerrd certwo cersum cercomb1 cercomb2 {
	fit "bw_`bw'"    rdrobust y x, bwselect(`bw')
}
fit "c02"            rdrobust y x, c(0.2)
fit "level90"        rdrobust y x, level(90)
fit "scalepar"       rdrobust y x, scalepar(2)
fit "scaleregul0"    rdrobust y x, scaleregul(0)
fit "stdvars_off"    rdrobust y x, stdvars(off)
fit "bwrestrict_off" rdrobust y x, bwrestrict(off)
fit "bwcheck"        rdrobust y x, bwcheck(30)
fit "all"            rdrobust y x, all

* Variance estimators.
fit "nn5"            rdrobust y x, vce(nn 5)
foreach v in hc0 hc1 hc2 hc3 {
	fit "`v'"        rdrobust y x, vce(`v')
}
fit "hc3_vlev"       rdrobust y x, vce(hc3) vleverage
foreach v in cr1 cr2 cr3 {
	fit "`v'"        rdrobust y x, vce(`v' cl)
}
fit "cluster"        rdrobust y x, vce(cluster cl)
fit "hc2_cl"         rdrobust y x, vce(hc2 cl)

* Manual bandwidths.
fit "h03"            rdrobust y x, h(0.3)
fit "h0304"          rdrobust y x, h(0.3 0.4)
fit "h03b05"         rdrobust y x, h(0.3) b(0.5)
fit "h03b0506"       rdrobust y x, h(0.3 0.35) b(0.5 0.6)
fit "rho"            rdrobust y x, rho(0.8)
fit "h03rho"         rdrobust y x, h(0.3) rho(0.6)
fit "h03_hc2"        rdrobust y x, h(0.3) vce(hc2)

* Covariates, weights, derivatives, fuzzy designs.
fit "covs"           rdrobust y x, covs(z1 z2 z3)
fit "covs_hc1"       rdrobust y x, covs(z1 z2 z3) vce(hc1)
fit "covs_cr2"       rdrobust y x, covs(z1 z2) vce(cr2 cl)
fit "covs_invsym"    rdrobust y x, covs(z1 z2) covs_drop(invsym)
fit "weights"        rdrobust y x, weights(w)
fit "weights_hc3"    rdrobust y x, weights(w) vce(hc3)
fit "deriv1"         rdrobust y x, deriv(1)
fit "deriv1_covs"    rdrobust y x, deriv(1) covs(z1)
fit "fuzzy"          rdrobust yf x, fuzzy(t)
fit "fuzzy_sharpbw"  rdrobust yf x, fuzzy(t sharpbw)
fit "fuzzy_covs"     rdrobust yf x, fuzzy(t) covs(z1 z2)
fit "fuzzy_hc1"      rdrobust yf x, fuzzy(t) vce(hc1)
fit "fuzzy_cr1"      rdrobust yf x, fuzzy(t) vce(cr1 cl)
fit "fuzzy_cr3"      rdrobust yf x, fuzzy(t) vce(cr3 cl)
fit "fuzzy_deriv1"   rdrobust yf x, fuzzy(t) deriv(1)
fit "fuzzy_covs_cr2" rdrobust yf x, fuzzy(t) covs(z1 z2) vce(cr2 cl)
fit "fuzzy_all"      rdrobust yf x, fuzzy(t) all

* Branches the specs above miss: one-sided compliance, second derivatives, covariates kept
* as given, weights with clusters, a third-order fit.
generate double t1 = t * (x >= 0)
fit "fuzzy_onesided" rdrobust yf x, fuzzy(t1)
fit "deriv2"         rdrobust y x, deriv(2)
fit "deriv2_covs"    rdrobust y x, deriv(2) covs(z1 z2)
fit "covs_off"       rdrobust y x, covs(z1 z2 z3) covs_drop(off)
fit "weights_cr1"    rdrobust y x, weights(w) vce(cr1 cl)
fit "p3_uni_cr3"     rdrobust y x, p(3) kernel(uni) vce(cr3 cl)
fit "c02_mass"       rdrobust yd xd, c(0.2)
fit "bws_onesided"   rdbwselect yf x, fuzzy(t1) all

* A running variable with mass points.
fit "mass_adjust"    rdrobust yd xd
fit "mass_check"     rdrobust yd xd, masspoints(check)
fit "mass_off"       rdrobust yd xd, masspoints(off)
fit "mass_hc1"       rdrobust yd xd, vce(hc1)
fit "mass_off_hc1"   rdrobust yd xd, masspoints(off) vce(hc1)
fit "mass_cerrd"     rdrobust yd xd, bwselect(cerrd)

* rdbwselect.
fit "bws_default"    rdbwselect y x
fit "bws_all"        rdbwselect y x, all
fit "bws_all_p2"     rdbwselect y x, all p(2) kernel(epa)
fit "bws_covs"       rdbwselect y x, covs(z1 z2 z3) all
fit "bws_fuzzy"      rdbwselect yf x, fuzzy(t) all
fit "bws_cr1"        rdbwselect y x, vce(cr1 cl) all
fit "bws_hc3"        rdbwselect y x, vce(hc3) all
fit "bws_mass"       rdbwselect yd xd, all
fit "bws_weights"    rdbwselect y x, weights(w) all
fit "bws_deriv1"     rdbwselect y x, deriv(1) all

* rdplot.
plotfit "rdp_default"   rdplot y x,
plotfit "rdp_p2"        rdplot y x, p(2)
foreach b in es esmv espr esmvpr qs qsmv qspr qsmvpr {
	plotfit "rdp_`b'"   rdplot y x, binselect(`b')
}
plotfit "rdp_nbins"     rdplot y x, nbins(10)
plotfit "rdp_nbins2"    rdplot y x, nbins(8 12)
plotfit "rdp_scale"     rdplot y x, scale(2)
plotfit "rdp_scale2"    rdplot y x, scale(0.5 1.5) binselect(qs)
plotfit "rdp_h"         rdplot y x, h(0.5)
plotfit "rdp_h2tri"     rdplot y x, h(0.4 0.6) kernel(triangular)
plotfit "rdp_epa"       rdplot y x, kernel(epa) p(1)
plotfit "rdp_weights"   rdplot y x, weights(w)
plotfit "rdp_covs"      rdplot y x, covs(z1 z2)
plotfit "rdp_covs_p1"   rdplot y x, covs(z1) p(1) h(0.4)
plotfit "rdp_covs_zero" rdplot y x, covs(z1 z2) covs_eval(zero)
plotfit "rdp_support"   rdplot y x, support(-1.5 1.5)
plotfit "rdp_ci"        rdplot y x, ci(95)
plotfit "rdp_ci90"      rdplot y x, ci(90) shade binselect(qsmv)
plotfit "rdp_c02"       rdplot y x, c(0.2)
plotfit "rdp_mass"      rdplot yd xd,
plotfit "rdp_mass_off"  rdplot yd xd, masspoints(off)
plotfit "rdp_mass_qs"   rdplot yd xd, binselect(qs)

file close fix
