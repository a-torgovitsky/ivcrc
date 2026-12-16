* Compare rank estimates from the qreg loop (ivcrc default) with qrprocess
* methods proqreg and 1step (fastqr): run time, correlation with the qreg
* ranks, and largest absolute rank difference.
* Data: simulated continuous x, simulated x with bunching, and nlsw88 hours.
* Requires qrprocess and moremata (ssc install qrprocess, ssc install moremata).
* Run time: a few minutes.
clear all
set processors 4
set seed 12345
capture program drop rk_qreg
program rk_qreg
	args x z w R out
	forval s = 1/`=`R'-1' {
		quietly _qreg `x' `z' `w', quantile(`=`s'/`R'')
		tempvar q i`s'
		quietly predict `q'
		quietly gen `i`s'' = `q' <= `x'
		local l `l' `i`s''
	}
	quietly egen `out' = rowmean(`l')
end
capture program drop rk_qrp
program rk_qrp
	args x z w R out meth
	local g `=1/`R''(`=1/`R'')`=(`R'-1)/`R''
	quietly qrprocess `x' `z' `w', quantile(`g') vce(novar) method(`meth')
	tempvar st
	quietly predict `st', rearranged(`g')
	forval s = 1/`=`R'-1' {
		tempvar i`s'
		quietly gen `i`s'' = `st'`s' <= `x'
		local l `l' `i`s''
	}
	quietly egen `out' = rowmean(`l')
	drop `st'*
end
tempname res
tempfile results
postfile `res' str12 data n R str8 meth secs corr maxdiff using `results'
foreach dgp in smooth bunched nlsw88 {
local nlist 2000 10000 50000
if "`dgp'"=="nlsw88" local nlist 0
foreach n of local nlist {
	clear
	if "`dgp'"=="nlsw88" {
		sysuse nlsw88, clear
		keep if !missing(wage, hours, ttl_exp, tenure)
		rename (hours ttl_exp tenure) (x z w)
		local n = _N
	}
	else {
	quietly set obs `n'
	gen z = rnormal()
	gen w = rnormal()
	gen u = runiform()
	gen x = 1 + z + .5*w + (1 + .5*abs(z))*invnormal(u)
	if "`dgp'"=="bunched" replace x = round(x) if runiform() < .5
	if "`dgp'"=="bunched" replace x = 1 if runiform() < .3
	}
	foreach R in 50 100 {
		timer clear
		timer on 1
		rk_qreg x z w `R' r_qreg
		timer off 1
		quietly timer list 1
		post `res' ("`dgp'") (`n') (`R') ("qreg") (r(t1)) (1) (0)
		foreach m in proqreg 1step {
			timer clear
			timer on 1
			capture noisily rk_qrp x z w `R' r_`m' `m'
			timer off 1
			quietly timer list 1
			local t = r(t1)
			quietly corr r_qreg r_`m'
			local c = r(rho)
			tempvar d
			quietly gen `d' = abs(r_qreg - r_`m')
			quietly summarize `d'
			post `res' ("`dgp'") (`n') (`R') ("`m'") (`t') (`c') (r(max))
			drop `d' r_`m'
		}
		drop r_qreg
		display "done `dgp' n=`n' R=`R'"
	}
}
}
postclose `res'
use `results', clear
format secs corr maxdiff %9.4f
list, sepby(data n R) noobs
