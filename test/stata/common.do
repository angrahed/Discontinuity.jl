* Programs the fixture do-files share. A fixture file is a CSV of (spec, name, value) rows:
* every scalar and every matrix element a command leaves in e(), written with %24.17g so
* that the text gives back the same double. A command that fails leaves the row (spec, _rc, rc).

capture program drop dumpe
program define dumpe
	args spec
	local scalars : e(scalars)
	foreach s of local scalars {
		file write fix `"`spec'"' "," "`s'" "," %24.17g (e(`s')) _n
	}
	local mats : e(matrices)
	foreach m of local mats {
		tempname M
		matrix `M' = e(`m')
		local R = rowsof(`M')
		local C = colsof(`M')
		forvalues i = 1/`R' {
			forvalues j = 1/`C' {
				file write fix `"`spec'"' "," "`m'[`i' `j']" "," %24.17g (`M'[`i',`j']) _n
			}
		}
	}
end

* fit "name" command ...: runs the command and writes what it left in e() under the name.
capture program drop fit
program define fit
	gettoken spec 0 : 0
	display as text _n "{hline 70}" _n "spec: `spec'" _n "`0'"
	capture noisily `0'
	if _rc {
		file write fix `"`spec'"' ",_rc," (_rc) _n
	}
	else dumpe `"`spec'"'
end

* plotfit "name" rdplot y x, options: runs rdplot with genvars, writes its e() and then, for
* each bin, the variables genvars made (as "bin<id>_<name>").
capture program drop plotfit
program define plotfit
	gettoken spec 0 : 0
	display as text _n "{hline 70}" _n "spec: `spec'" _n "`0'"
	preserve
	capture noisily `0' genvars hide
	if _rc {
		file write fix `"`spec'"' ",_rc," (_rc) _n
		restore
		exit
	}
	dumpe `"`spec'"'
	quietly {
		keep if !missing(rdplot_id)
		bysort rdplot_id: keep if _n == 1
		sort rdplot_id
	}
	forvalues i = 1/`=_N' {
		local id = rdplot_id[`i']
		foreach v in N min_bin max_bin mean_bin mean_x mean_y se_y ci_l ci_r {
			file write fix `"`spec'"' "," "bin`id'_`v'" "," %24.17g (rdplot_`v'[`i']) _n
		}
	}
	restore
end
