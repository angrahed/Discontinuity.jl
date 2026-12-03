* Times rdrobust, rdbwselect, rdplot, rddensity, binsregselect, binsreg, binsqreg and binslogit
* on benchmark/data/bench_<n>.csv and writes the times and the main estimates to
* benchmark/results/stata_<n>.csv. Each command runs three times and the fastest counts, since
* Stata's times vary.
*
*     cd benchmark && stata-mp -b do stata_bench.do 100000 && rm stata_bench.log

version 16
args n
import delimited using data/bench_`n'.csv, asdouble clear
set matafavor speed
file open res using results/stata_`n'.csv, write replace
file write res "command,seconds,name,value" _n

capture program drop bench
program define bench
	gettoken name 0 : 0
	local best = .
	forvalues r = 1/3 {
		timer clear 1
		timer on 1
		quietly `0'
		timer off 1
		quietly timer list 1
		local best = min(`best', r(t1))
	}
	foreach s in tau_cl se_tau_rb h_l b_l J_star_l J_star_r h_mserd T_q nbinsdpi {
		capture confirm scalar e(`s')
		if !_rc file write res "`name'," %12.6f (`best') ",`s'," %24.17g (e(`s')) _n
	}
	capture confirm matrix e(nbins_by)
	if !_rc file write res "`name'," %12.6f (`best') ",nbins_by," %24.17g (el(e(nbins_by), 1, 1)) _n
end

bench "rdrobust"       rdrobust y x
bench "rdrobust_hc1"   rdrobust y x, vce(hc1)
bench "rdrobust_covs"  rdrobust y x, covs(z)
bench "rdrobust_cr1"   rdrobust y x, vce(cr1 cl)
bench "rdbwselect_all" rdbwselect y x, all
bench "rdplot"         rdplot y x, hide
bench "rddensity"      rddensity x
bench "binsregselect"  binsregselect y x, randcut(1)
bench "binsreg"        binsreg y x, randcut(1) line(T) ci(T) noplot
bench "binsqreg"       binsqreg y x, randcut(1) ci(T) noplot
gen byte yb = y > 0.5
bench "binslogit"      binslogit yb x, randcut(1) ci(T) noplot

file close res
