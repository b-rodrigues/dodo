*! version 1.0.2  11dec2026  I I Bolotov
program define etsauto_p
	version 16.0
	/*
		predict after etsauto: one-step fitted values (xb, the default) in the
		sample and point forecasts after it, or the residuals (additive errors,
		or relative errors of a multiplicative error model). The computation
		runs in etsauto, whose Mata functions are private to etsauto.ado.
	*/
	if "`e(cmd)'" != "etsauto" {
		error 301
	}
	etsauto __predict `0'
end
