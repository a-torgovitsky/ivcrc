* Check whether qrprocess methods reach the quantile regression minimum
* that _qreg finds, at quantiles .02(.02).98, for nlsw88 hours on ttl_exp and
* tenure (49% of observations at exactly 40 hours).
* Requires qrprocess and moremata.
clear all
set processors 4
sysuse nlsw88, clear
keep if !missing(hours, ttl_exp, tenure)
matrix O = J(49,1,.)
forval j = 1/49 {
	quietly _qreg hours ttl_exp tenure, quantile(`=`j'/50')
	quietly predict r0
	quietly replace r0 = hours - r0
	quietly gen l0 = r0*(`j'/50 - (r0<0))
	quietly summarize l0
	matrix O[`j',1] = r(sum)
	drop r0 l0
}
foreach m in qreg fn pqreg pfn proqreg profn 1step {
	timer clear
	timer on 1
	quietly qrprocess hours ttl_exp tenure, quantile(.02(.02).98) vce(novar) method(`m')
	timer off 1
	quietly timer list 1
	local t = r(t1)
	matrix M = e(sum_mdev)
	local worst 0
	local nbad 0
	forval j = 1/49 {
		local rel = (M[1,`j'] - O[`j',1])/O[`j',1]
		if `rel' > `worst' local worst = `rel'
		if `rel' > 1e-6 local nbad = `nbad' + 1
	}
	display %8s "`m'" "  secs " %6.2f `t' "  quantiles above qreg minimum: " %2.0f `nbad' "/49   worst excess " %6.1f 100*`worst' "%"
}
