* Writes test/fixtures/binsglm.csv: what binslogit, binsprobit and binsglm (binsreg 2.2) leave
* in e() on the made-up sample binsglm_sample.csv, and the plot data their savedata() writes (as
* "sd_<variable>[row 1]", missing values left out), one block of rows per specification. The
* "eng_" specs are logit, probit and glm themselves on a small design, e(b) and e(V), for the
* GLM fits on their own.
*
*     cd test/stata && stata-mp -b do binsglm.do && rm binsglm.log
*
* Stata's maximum-likelihood fits stop on ml's tolerances (tolerance 1e-6, ltolerance 1e-7,
* nrtolerance 1e-5), which leave logit and probit up to about 1e-10 from the optimum and glm, whose
* ml gradient stalls near 1e-7, up to about 1e-6. Most binscatter specs therefore run twice: as
* given (the contract, which the tests compare loosely), and as "<spec>_t" converged, which the
* tests compare to 1e-9: logit and probit with tolerances of 1e-14 through logitopt() and
* probitopt(), glm by IRLS through glmopt(irls). IRLS reports the expected information, the
* observed one only for canonical links, so only specs with canonical links have a binsglm twin.
* The uniform bands' critical values are simulated, so those specs use nsims(20000) and the tests
* compare them within simulation error.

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

* fitplot "spec" command ..., options: runs the command with savedata() and writes e() and the
* data.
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

* twin "spec" command ..., options: fitplot as given, and as "spec_t" with tight tolerances.
capture program drop twin
program define twin
	gettoken spec 0 : 0
	gettoken cmd : 0
	local tight "tolerance(1e-14) ltolerance(0) nrtolerance(1e-13) iterate(50)"
	if ("`cmd'" == "binslogit")  local topt "logitopt(`tight')"
	if ("`cmd'" == "binsprobit") local topt "probitopt(`tight')"
	if ("`cmd'" == "binsglm")    local topt "glmopt(irls ltolerance(1e-12))"
	fitplot `"`spec'"' `0'
	fitplot `"`spec'_t"' `0' `topt'
end

* glmtwin "spec" glm ...: glm as binsglm runs it (ml, default tolerances), and as "spec_irls" by
* iteratively reweighted least squares run to convergence.
capture program drop glmtwin
program define glmtwin
	gettoken spec 0 : 0
	fit `"`spec'"' `0'
	fit `"`spec'_irls"' `0' irls ltolerance(1e-15)
end

* errfit "spec" command ...: a command that should fail. Some of the ado-files' checks end with
* a bare `exit`, which stops the command with return code 0 and no results, so this writes the
* return code and the number of e() scalars the command left (none when it stopped).
capture program drop errfit
program define errfit
	gettoken spec 0 : 0
	display as text _n "{hline 70}" _n "spec: `spec'" _n "`0'"
	ereturn clear
	capture noisily `0'
	local rc = _rc
	local sc : e(scalars)
	file write fix `"`spec'"' ",_rc," (`rc') _n
	file write fix `"`spec'"' ",n_scalars," (`: word count `sc'') _n
end

import delimited using ../fixtures/binsglm_sample.csv, asdouble clear

* Values of the controls for at().
tempfile atfile
preserve
clear
set obs 1
gen double z1 = 0.3
gen double z2 = 0.6
save `atfile'
restore

file open fix using ../fixtures/binsglm.csv, write replace
file write fix "spec,name,value" _n

* ---------------------------------------------------------------------------------------
* The GLM fits on their own: a cubic in x and z1, without a constant.

gen double one = 1
gen double x2 = x^2
gen double x3 = x^3
local tight "tolerance(1e-14) ltolerance(0) nrtolerance(1e-13) iterate(50)"
local X "one x x2 x3 z1"

fit "eng_logit_robust"     logit yb `X', nocon vce(robust) `tight'
fit "eng_logit_oim"        logit yb `X', nocon vce(oim) `tight'
fit "eng_logit_opg"        logit yb `X', nocon vce(opg) `tight'
fit "eng_logit_cluster"    logit yb `X', nocon vce(cluster cl) `tight'
fit "eng_logit_pw"         logit yb `X' [pw=w], nocon `tight'
fit "eng_logit_pw_cluster" logit yb `X' [pw=w], nocon vce(cluster cl) `tight'
fit "eng_logit_fw"         logit yb `X' [fw=fw], nocon vce(robust) `tight'
fit "eng_logit_fw_oim"     logit yb `X' [fw=fw], nocon vce(oim) `tight'
fit "eng_logit_fw_opg"     logit yb `X' [fw=fw], nocon vce(opg) `tight'
fit "eng_logit_fw_cluster" logit yb `X' [fw=fw], nocon vce(cluster cl) `tight'
fit "eng_probit_robust"    probit yb `X', nocon vce(robust) `tight'
fit "eng_probit_oim"       probit yb `X', nocon vce(oim) `tight'
fit "eng_probit_pw_cl"     probit yb `X' [pw=w], nocon vce(cluster cl) `tight'
glmtwin "eng_gauss_robust"     glm yn `X', nocon family(gaussian) vce(robust)
glmtwin "eng_gauss_oim"        glm yn `X', nocon family(gaussian) vce(oim)
glmtwin "eng_gauss_opg"        glm yn `X', nocon family(gaussian) vce(opg)
glmtwin "eng_gauss_fw_oim"     glm yn `X' [fw=fw], nocon family(gaussian) vce(oim)
glmtwin "eng_gauss_log_oim"    glm yg `X', nocon family(gaussian) link(log) vce(oim)
glmtwin "eng_bin_logit"        glm yb `X', nocon family(binomial) vce(robust)
glmtwin "eng_bin_probit_oim"   glm yb `X', nocon family(binomial) link(probit) vce(oim)
glmtwin "eng_bin_cloglog"      glm yb `X', nocon family(binomial) link(cloglog) vce(robust)
glmtwin "eng_bin_loglog_oim"   glm yb `X', nocon family(binomial) link(loglog) vce(oim)
glmtwin "eng_bin_opower"       glm yb `X', nocon family(binomial) link(opower 0.5) vce(oim)
glmtwin "eng_pois_robust"      glm yc `X', nocon family(poisson) vce(robust)
glmtwin "eng_pois_oim"         glm yc `X', nocon family(poisson) vce(oim)
glmtwin "eng_pois_cluster"     glm yc `X', nocon family(poisson) vce(cluster cl)
glmtwin "eng_pois_fw_opg"      glm yc `X' [fw=fw], nocon family(poisson) vce(opg)
glmtwin "eng_pois_pw"          glm yc `X' [pw=w], nocon family(poisson)
glmtwin "eng_pois_sqrt_oim"    glm yc `X', nocon family(poisson) link(power 0.5) vce(oim)
glmtwin "eng_gamma_oim"        glm yg `X', nocon family(gamma) vce(oim)
glmtwin "eng_gamma_log_oim"    glm yg `X', nocon family(gamma) link(log) vce(oim)
glmtwin "eng_gamma_log_rob"    glm yg `X', nocon family(gamma) link(log) vce(robust)
glmtwin "eng_ig_log_oim"       glm yg `X', nocon family(igaussian) link(log) vce(oim)
glmtwin "eng_nb_log_oim"       glm yc `X', nocon family(nbinomial 1) link(log) vce(oim)
glmtwin "eng_nb2_log_rob"      glm yc `X', nocon family(nbinomial 2) link(log) vce(robust)
drop one x2 x3

* ---------------------------------------------------------------------------------------
* binslogit

twin "lg_default"       binslogit yb x,
twin "lg_all"           binslogit yb x, line(T) ci(T) cb(T) polyreg(2) polyregcigrid(3) linegrid(5) cbgrid(5) polyreggrid(5) nsims(20000) simsseed(1)
twin "lg_user"          binslogit yb x, dots(1 1) line(1 1) ci(2 2) cb(2 2) nbins(10) linegrid(4) cbgrid(4) nsims(20000) simsseed(2)
twin "lg_w"             binslogit yb x z1 z2, dots(0 0) ci(1 1) cb(1 1) polyreg(2) polyregcigrid(3) polyreggrid(3) nbins(12) cbgrid(3) nsims(20000) simsseed(3)
twin "lg_w_median"      binslogit yb x z1 z2, at(median) line(T) ci(T) linegrid(3)
twin "lg_w_zero"        binslogit yb x z1, at(0) dots(1 1) ci(2 2) nbins(10)
twin "lg_w_user"        binslogit yb x z1 z2, at(`atfile') dots(1 1) line(1 1) ci(2 1) nbins(9) linegrid(3)
twin "lg_by"            binslogit yb x, by(g) line(T) ci(T) linegrid(3)
twin "lg_by_w"          binslogit yb x z1, by(g) dots(1 1) cb(2 2) nbins(8) cbgrid(3) nsims(20000) simsseed(4)
twin "lg_by_same"       binslogit yb x, by(g) samebinsby ci(T) polyreg(1) polyreggrid(3)
twin "lg_deriv1"        binslogit yb x, deriv(1) dots(2 2) line(2 2) ci(3 3) cb(3 3) nbins(8) linegrid(3) cbgrid(3) nsims(20000) simsseed(5)
twin "lg_deriv1_w"      binslogit yb x z1, deriv(1) dots(1 1) ci(2 2) polyreg(3) polyregcigrid(2) polyreggrid(3) nbins(8)
twin "lg_deriv1_avar"   binslogit yb x z1, deriv(1) asyvar(on) dots(1 1) ci(2 2) cb(2 2) nbins(8) cbgrid(2) nsims(20000) simsseed(6)
twin "lg_nolink"        binslogit yb x, nolink line(T) ci(T) polyreg(1) polyregcigrid(2) linegrid(3)
twin "lg_nolink_deriv2" binslogit yb x z1, nolink deriv(2) dots(2 2) ci(3 3) polyreg(3) polyregcigrid(2) nbins(6)
twin "lg_fw"            binslogit yb x [fw=fw], ci(T) line(T) linegrid(3)
twin "lg_pw"            binslogit yb x [pw=w], dots(1 1) ci(2 2) nbins(10)
twin "lg_pw_median"     binslogit yb x z1 [pw=w], at(median) dots(1 1) ci(1 1) nbins(8)
twin "lg_cluster"       binslogit yb x, vce(cluster cl) ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(7)
twin "lg_cluster_fw"    binslogit yb x z2 [fw=fw], vce(cluster cl) dots(1 1) ci(1 1) nbins(8)
twin "lg_oim"           binslogit yb x, vce(oim) ci(T)
twin "lg_opg"           binslogit yb x, vce(opg) dots(1 1) ci(1 1) nbins(8)
twin "lg_oim_massoff"   binslogit yb x, vce(oim) masspoints(off) ci(T)
* Stata fails there (binsregselect runs regress with vce(oim)); the ado-files mean to select
* with vce(ols), and with the number of bins that gives Stata's fits run.
quietly binsregselect yb x, vce(ols) masspoints(off)
local J = e(nbinsdpi)
twin "lg_oim_massoff_J" binslogit yb x, vce(oim) masspoints(off) ci(T) nbins(`J')
twin "lg_rot"           binslogit yb x, binsmethod(rot) ci(T)
twin "lg_es"            binslogit yb x, binspos(es) ci(T) line(T) linegrid(3)
twin "lg_userknots"     binslogit yb x, binspos(-0.5 0 0.5) ci(1 1) line(1 1) linegrid(3)
twin "lg_pselect"       binslogit yb x, pselect(0 1 2) nbins(10) ci(T) line(T) linegrid(3)
twin "lg_mass"          binslogit ybd xd, ci(T) line(T) linegrid(3)
twin "lg_veryfew"       binslogit ybd xd, masspoints(veryfew) ci(T) polyreg(1) polyreggrid(2)
twin "lg_fewobs"        binslogit ybd xd, nbins(40) ci(T)
twin "lg_fewobs_w"      binslogit ybd xd z1, deriv(1) nbins(40) ci(T)
twin "lg_dotsgrid"      binslogit yb x, dotsgrid(mean 3) cigrid(2) ci(1 1) nbins(8)
twin "lg_p0_avar"       binslogit yb x z1, asyvar(on) dots(0 0) ci(0 0) cb(0 0) nbins(10) cigrid(mean 2) cbgrid(2) nsims(20000) simsseed(8)
twin "lg_p0_w"          binslogit yb x z1, dots(0 0) ci(0 0) nbins(10) cigrid(2)
twin "lg_level90"       binslogit yb x, level(90) ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(9)
twin "lg_line_s0"       binslogit yb x, dots(1 0) line(1 0) cb(2 0) nbins(6) linegrid(2) cbgrid(2) nsims(20000) simsseed(10)
errfit "lg_err_deriv2"  binslogit yb x, deriv(2) dots(2 2) nbins(6) noplot

* ---------------------------------------------------------------------------------------
* binsprobit

twin "pr_default"       binsprobit yb x,
twin "pr_all"           binsprobit yb x, line(T) ci(T) cb(T) polyreg(2) polyregcigrid(3) linegrid(3) cbgrid(3) polyreggrid(3) nsims(20000) simsseed(11)
twin "pr_w_deriv1"      binsprobit yb x z1, deriv(1) dots(1 1) line(1 1) ci(2 2) polyreg(2) polyregcigrid(2) nbins(8) linegrid(3)
twin "pr_nolink"        binsprobit yb x, nolink ci(T) line(T) linegrid(3)
twin "pr_cluster_pw"    binsprobit yb x [pw=w], vce(cluster cl) ci(T)
twin "pr_by"            binsprobit yb x, by(g) ci(1 1) nbins(7)
twin "pr_oim_fw"        binsprobit yb x [fw=fw], vce(oim) dots(1 1) ci(1 1) nbins(8)
twin "pr_mass"          binsprobit ybd xd, ci(T)
twin "pr_fewobs"        binsprobit ybd xd z1, nbins(40) ci(T)
twin "pr_avar"          binsprobit yb x z1, asyvar(on) dots(1 1) ci(2 2) nbins(8)

* ---------------------------------------------------------------------------------------
* binsglm

twin "gl_gauss"         binsglm yn x, ci(T) line(T) linegrid(3)
twin "gl_gauss_oim"     binsglm yn x z1, vce(oim) dots(1 1) ci(1 1) nbins(8)
fitplot "gl_gauss_log"     binsglm yg x, family(gaussian) link(log) dots(1 1) ci(1 1) nbins(8)
twin "gl_gauss_massoff" binsglm yn x, vce(oim) masspoints(off) ci(T)
quietly binsregselect yn x, vce(ols) masspoints(off)
local J = e(nbinsdpi)
twin "gl_gauss_massoff_J" binsglm yn x, vce(oim) masspoints(off) ci(T) nbins(`J')
twin "gl_bin"           binsglm yb x, family(binomial) ci(T) line(T) linegrid(3)
fitplot "gl_bin_probit"    binsglm yb x, family(binomial) link(probit) ci(T) cb(T) cbgrid(3) nsims(20000) simsseed(12)
fitplot "gl_bin_cloglog"   binsglm yb x z1, family(binomial) link(cloglog) dots(1 1) ci(1 1) polyreg(2) polyregcigrid(2) nbins(8)
fitplot "gl_bin_loglog"    binsglm yb x, family(binomial) link(loglog) deriv(1) dots(1 1) ci(2 2) nbins(8)
fitplot "gl_bin_opower"    binsglm yb x, family(binomial) link(opower 0.5) dots(1 1) ci(1 1) nbins(8)
twin "gl_pois"          binsglm yc x, family(poisson) line(T) ci(T) cb(T) polyreg(2) polyregcigrid(2) linegrid(3) cbgrid(3) polyreggrid(3) nsims(20000) simsseed(13)
twin "gl_pois_deriv"    binsglm yc x z1 z2, family(poisson) deriv(1) dots(1 1) ci(2 2) polyreg(2) polyregcigrid(2) nbins(8)
fitplot "gl_pois_sqrt"     binsglm yc x, family(poisson) link(power 0.5) dots(1 1) ci(1 1) nbins(8)
fitplot "gl_pois_ident"    binsglm yc x, family(poisson) link(identity) dots(1 1) ci(1 1) nbins(8)
twin "gl_pois_nolink"   binsglm yc x z1, family(poisson) nolink deriv(2) dots(2 2) ci(3 3) nbins(6)
twin "gl_pois_by_pw"    binsglm yc x [pw=w], family(poisson) by(g) ci(1 1) nbins(6)
twin "gl_pois_cluster"  binsglm yc x, family(poisson) vce(cluster cl) ci(T)
twin "gl_pois_opg_fw"   binsglm yc x [fw=fw], family(poisson) vce(opg) dots(1 1) ci(1 1) nbins(8)
twin "gl_pois_mass"     binsglm yc xd, family(poisson) ci(T)
twin "gl_pois_fewobs"   binsglm yc xd z1, family(poisson) nbins(40) ci(T)
twin "gl_pois_avar"     binsglm yc x z1, family(poisson) asyvar(on) deriv(1) dots(1 1) ci(2 2) nbins(8)
twin "gl_gamma"         binsglm yg x, family(gamma) ci(T)
fitplot "gl_gamma_log_oim" binsglm yg x z1, family(gamma) link(log) vce(oim) dots(1 1) ci(1 1) nbins(8)
fitplot "gl_ig_log"        binsglm yg x, family(igaussian) link(log) dots(1 1) ci(1 1) nbins(8)
twin "gl_ig"            binsglm yg x, family(igaussian) dots(1 1) ci(1 1) nbins(6)
fitplot "gl_nb"            binsglm yc x, family(nbinomial 1) link(log) ci(T)
fitplot "gl_nb2_fw"        binsglm yc x [fw=fw], family(nbinomial 2) link(log) ci(1 1) nbins(8)
errfit "gl_err_nbcanon" binsglm yc x, family(nbinomial) noplot
errfit "gl_err_binom2" binsglm yb x, family(binomial 2) noplot
errfit "gl_err_link" binsglm yb x, family(binomial) link(nbinomial) noplot
errfit "gl_err_deriv2" binsglm yc x, family(poisson) deriv(2) dots(2 2) nbins(6) noplot

file close fix
