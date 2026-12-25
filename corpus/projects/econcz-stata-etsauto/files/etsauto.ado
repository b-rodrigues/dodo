*! version 1.0.2  11dec2026  I I Bolotov
program define etsauto, eclass byable(recall) sortpreserve
	version 16.0
	/*
		Finds the best exponential smoothing state space model ETS(E,T,S) of a
		time series by the information criterion (AICc, AIC or BIC), with the
		model space, initial states, Nelder-Mead estimation, admissibility
		conditions and prediction intervals of the ets() function of the R
		package forecast (Hyndman et al., 2002, 2008). The best model is
		posted in e(), and all estimated models are returned in e(models).
		It is the exponential smoothing sister program of arimaauto.

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 11 December 2026
	*/
	// predict (called by etsauto_p: the Mata functions of an ado-file are
	// private to it)
	gettoken first rest : 0
	if `"`first'"' == "__predict" {
		_etsauto_predict `rest'
		exit 0
	}
	// replay last result
	if replay() {
		if "`e(cmd)'" != "etsauto" {
			error 301
		}
		if _by() {
			error 190
		}
		syntax [, noMODels]
		_etsauto_display `models'
		exit 0
	}
	// syntax
	syntax varname(ts numeric) [if] [in] [,									///
		Model(string) DAMPed(string) IC(string) ADDitive MTRend NORESTrict	///
		BOUNDs(string) LOWer(numlist min=4 max=4)							///
		UPPer(numlist min=4 max=4) PERiod(integer -1) NMSE(integer 3)		///
		FORecast(integer 0) FLevel(cilevel) TRACE(integer 0) noMODels		///
	]
	// adjust and preprocess options
	tempname b msp init last fc
	loc model  = strupper(cond(`"`model'"'  == "", "ZZZ",  `"`model'"'))
	loc ic     = strlower(cond(`"`ic'"'     == "", "aicc", `"`ic'"'))
	loc bounds = strlower(cond(`"`bounds'"' == "", "both", `"`bounds'"'))
	loc damped = strlower(`"`damped'"')
	if ! ustrregexm("`model'", "^[AMZ][NAMZ][NAMZ]$") {
		di as err "model() must be three letters: error A, M or Z; trend"	///
				  " N, A, M or Z; season N, A, M or Z"
		exit 198
	}
	if "`ic'" == "sic" loc ic "bic"			// as arimaauto: SIC = BIC
	if ! inlist("`ic'", "aicc", "aic", "bic") {
		di as err "ic() must be aicc, aic or bic (sic)"
		exit 198
	}
	if ! inlist("`bounds'", "both", "usual", "admissible") {
		di as err "bounds() must be both, usual or admissible"
		exit 198
	}
	if ! inlist("`damped'", "", "true", "false", "yes", "no", "1", "0") {
		di as err "damped() must be true or false"
		exit 198
	}
	loc damped = cond("`damped'" == "", ".",							///
				 cond(inlist("`damped'", "true", "yes", "1"), "1", "0"))
	if "`lower'" == "" loc lower 1e-4 1e-4 1e-4 0.8
	if "`upper'" == "" loc upper 0.9999 0.9999 0.9999 0.98
	if `nmse' < 1 | `nmse' > 30 {
		di as err "nmse() must be between 1 and 30"
		exit 198
	}
	if `forecast' < 0 {
		di as err "forecast() must be a positive integer"
		exit 198
	}
	// examine data
	qui tsset
	if "`r(panelvar)'" != "" {
		di as err "command may not be used with panel data; see xtetsu"
		exit 459
	}
	loc timevar `r(timevar)'
	loc delta   = r(tdelta)
	loc unit    `r(unit1)'
	if `period' < 0 {
		/* the seasonal period of the time unit, as frequency() of a ts in R */
		/* (as arimaauto, r; a weekly season is ignored, as in R's ets())    */
		loc period = cond("`unit'" == "q", 4, cond("`unit'" == "m", 12,		///
					 cond("`unit'" == "h", 2, cond("`unit'" == "w", 52, 1))))
	}
	marksample touse
	qui count if `touse'
	loc N = r(N)
	if `N' == 0 {
		error 2000
	}
	qui sum `timevar' if `touse', meanonly
	loc tmin = r(min)
	loc tmax = r(max)
	if round((`tmax' - `tmin') / `delta') + 1 != `N' {
		di as err "the sample of `varlist' must be a contiguous time series"	///
				  " without gaps or missing values"
		exit 459
	}
	// estimate
	mata: _etsauto_run("`varlist'", "`timevar'", "`touse'", "`model'",		///
		`damped', "`ic'", "`bounds'", ("`additive'" != ""),					///
		("`mtrend'" != ""), ("`norestrict'" == ""), strtoreal(tokens(		///
		"`lower'")), strtoreal(tokens("`upper'")), `period', `nmse',		///
		`forecast', `flevel', `trace', "`b'", "`msp'", "`init'", "`last'",	///
		"`fc'")
	// post results
	ereturn post `b', esample(`touse') depname(`varlist') obs(`N')
	foreach s in ll aic aicc bic sigma2 mse amse k period alpha beta gamma	///
	             phi bestmodel maxllf minaic minsic minaicc {
		ereturn scalar `s' = `_ets_`s''
	}
	ereturn hidden scalar m = `_ets_period'	// R's $m (used by xtetsu)
	ereturn scalar tmin   = `tmin'
	ereturn scalar tmax   = `tmax'
	ereturn scalar tdelta = `delta'
	ereturn local  error     `_ets_error'
	ereturn local  trend     `_ets_trend'
	ereturn local  season    `_ets_season'
	ereturn local  damped    `_ets_damped'
	ereturn local  method    `"`_ets_method'"'
	ereturn local  ic        `ic'
	ereturn local  bounds    `bounds'
	ereturn local  timevar   `timevar'
	ereturn local  title     "ETS model selected by `=cond("`ic'" == "aicc", "AICc", strupper("`ic'"))'"
	ereturn local  predict   etsauto_p
	ereturn local  cmd       etsauto
	ereturn matrix initstate = `init'
	ereturn matrix laststate = `last'
	ereturn matrix models    = `msp'
	if `forecast' {
		ereturn matrix forecasts = `fc'
		ereturn scalar flevel = `flevel'
	}
	_etsauto_display `models'
end

program define _etsauto_predict
	version 16.0
	syntax newvarname [if] [in] [, xb Residuals STDF Lower Upper			///
		Level(cilevel)]
	if "`e(cmd)'" != "etsauto" {
		error 301
	}
	if `: word count `xb' `residuals' `stdf' `lower' `upper'' > 1 {
		di as err "only one of xb, residuals, stdf, lower and upper is allowed"
		exit 198
	}
	/* 0 xb, 1 residuals, 2 stdf, 3 lower, 4 upper                           */
	loc type = cond("`residuals'" != "", 1, cond("`stdf'" != "", 2,		///
	           cond("`lower'" != "", 3, cond("`upper'" != "", 4, 0))))
	marksample touse, novarlist
	qui tsset
	mata: _etsauto_predict("`e(depvar)'", "`r(timevar)'", "`varlist'",	///
		"`touse'", `type', `level', "`typlist'")
	loc lab = cond(`type' == 0, "Fitted values and forecasts",				///
	          cond(`type' == 1, "Residuals",								///
	          cond(`type' == 2, "Standard error of the forecasts",			///
	          cond(`type' == 3, "Lower `level'% prediction limit",			///
	                            "Upper `level'% prediction limit"))))
	label var `varlist' "`lab', `e(method)'"
	if `type' >= 2 & ("`e(trend)'" == "M" |								///
	                  ("`e(error)'" == "A" & "`e(season)'" == "M")) {
		di as txt "note: no analytical prediction intervals for a"			///
		          " multiplicative trend or for additive errors with a"		///
		          " multiplicative season (R simulates them)"
	}
end

program define _etsauto_display
	version 16.0
	args nomodels
	tempname M B
	mat `M' = e(models)
	loc rn : rownames `M'
	if "`nomodels'" == "" {
		/* as arimaauto: codes as integers, parameters and criteria          */
		di as res _n "Model space:"
		loc rspec = "& - `= "& " * rowsof(`M')'"
		loc cspec = "& %6s | %5.0f & %5.0f & %6.0f & %6.0f | " +			///
		            "%7.4f & %7.4f & %7.4f & %7.4f | " +					///
		            "%10.4f & %10.4f & %10.4f & %10.4f | %9.0g & %3.0f &"
		matlist `M', rspec(`rspec') cspec(`cspec')
	}
	di
	loc labs `""Max LLF: " "Min AIC: " "Min SIC: " "Min AICc:""'
	foreach k in maxllf minaic minsic minaicc {
		gettoken lab labs : labs
		if e(`k') < . {
			di as res "`lab' Model " e(`k') ", `: word `=e(`k')' of `rn''"
		}
	}
	di as res _n "Best model based on "										///
		`"`=cond("`e(ic)'" == "aicc", "AICc", strupper("`e(ic)'"))'"'		///
		": Model " e(bestmodel) ", `e(method)'"
	di as txt _n "Sample: " as res e(N) as txt " observations, seasonal"	///
			  " period " as res e(period)
	di as txt _n "Smoothing parameters and initial states:"
	mat `B' = e(b)
	mat rownames `B' = `e(depvar)'
	matlist `B', format(%12.6g) noblank
	di as txt _n "sigma^2 = " as res %9.0g e(sigma2)							///
			  as txt "   log likelihood = " as res %10.4f e(ll)
	di as txt "AIC = " as res %10.4f e(aic) as txt "   AICc = "				///
			  as res %10.4f e(aicc) as txt "   BIC = " as res %10.4f e(bic)
	cap confirm matrix e(forecasts)
	if ! _rc {
		di as txt _n "Forecasts (" e(flevel) "% prediction intervals):"
		matlist e(forecasts), format(%12.6g) noblank
	}
end

version 16.0
mata:

struct _ets_fit {
	real scalar      err, trend, season, damped, m, n, ok, np
	real scalar      alpha, beta, gamma, phi
	real scalar      lik, loglik, aic, aicc, bic, sigma2, mse, amse
	real rowvector   par, init
	string rowvector pnames
	real colvector   e, fits
	real matrix      states
}

// --------------------------------------------------------------------------
// the state space recursions of etscalc() in forecast (C code), for additive
// (err 1) or multiplicative (err 2) errors, trend 0 N, 1 A, 2 M and season
// 0 N, 1 A, 2 M; returns the likelihood n * log(sum e^2) (+ 2 sum log|f|)
// --------------------------------------------------------------------------
real rowvector _ets_fcast(real scalar l, real scalar b, real rowvector s,
                          real scalar m, real scalar trend,
                          real scalar season, real scalar phi, real scalar h)
{
	real rowvector f
	real scalar    i, j, phistar

	f       = J(1, h, .)
	phistar = phi
	for (i = 0; i < h; i++) {
		if (trend == 0)      f[i+1] = l
		else if (trend == 1) f[i+1] = l + phistar * b
		else if (b < 0)      f[i+1] = .
		else                 f[i+1] = l * b^phistar
		j = m - 1 - i
		while (j < 0) j = j + m
		if (season == 1)      f[i+1] = f[i+1] + s[j+1]
		else if (season == 2) f[i+1] = f[i+1] * s[j+1]
		if (i < h - 1) {
			if (abs(phi - 1) < 1e-10) phistar = phistar + 1
			else                      phistar = phistar + phi^(i + 1)
		}
	}
	return(f)
}

real scalar _ets_calc(real colvector y, real scalar m, real rowvector x0,
                      real scalar err, real scalar trend, real scalar season,
                      real scalar alpha, real scalar beta, real scalar gamma,
                      real scalar phi, real scalar nmse, real colvector e,
                      real colvector fits, real matrix states,
                      real rowvector amse)
{
	real scalar    n, p, i, j, l, b, oldl, oldb, lik, lik2, tmp
	real scalar    q, phib, pp, r, t
	real rowvector s, olds, f, denom

	n = rows(y)
	p = cols(x0)
	if (season == 0) m = 1
	l = x0[1]
	b = (trend ? x0[2] : 0)
	s = (season ? x0[(2 + (trend > 0))..p] : J(1, 0, .))
	states = J(n + 1, p, .)
	states[1, .] = x0
	e     = J(n, 1, .)
	fits  = J(n, 1, .)
	amse  = J(1, nmse, 0)
	denom = J(1, nmse, 0)
	lik   = 0
	lik2  = 0
	for (i = 1; i <= n; i++) {
		oldl = l
		oldb = b
		olds = s
		f    = _ets_fcast(oldl, oldb, olds, m, trend, season, phi, nmse)
		if (f[1] >= .) return(.)
		fits[i] = f[1]
		e[i]    = (err == 1 ? y[i] - f[1] : (y[i] - f[1]) / f[1])
		for (j = 1; j <= nmse; j++) {
			if (i + j - 1 <= n) {
				denom[j] = denom[j] + 1
				tmp      = y[i + j - 1] - f[j]
				amse[j]  = (amse[j] * (denom[j] - 1) + tmp * tmp) / denom[j]
			}
		}
		// new level
		if (trend == 0) {
			q    = oldl
			phib = 0
		}
		else if (trend == 1) {
			phib = phi * oldb
			q    = oldl + phib
		}
		else if (abs(phi - 1) < 1e-10) {
			phib = oldb
			q    = oldl * oldb
		}
		else {
			phib = oldb^phi
			q    = oldl * phib
		}
		if (season == 0)      pp = y[i]
		else if (season == 1) pp = y[i] - olds[m]
		else                  pp = (abs(olds[m]) < 1e-10 ? 1e10 : y[i] / olds[m])
		l = q + alpha * (pp - q)
		// new growth
		if (trend) {
			if (trend == 1) r = l - oldl
			else            r = (abs(oldl) < 1e-10 ? 1e10 : l / oldl)
			b = phib + (beta / alpha) * (r - phib)
		}
		// new season
		if (season) {
			if (season == 1) t = y[i] - q
			else             t = (abs(q) < 1e-10 ? 1e10 : y[i] / q)
			s[1] = olds[m] + gamma * (t - olds[m])
			for (j = 2; j <= m; j++) s[j] = olds[j - 1]
		}
		states[i + 1, .] = (l, (trend ? b : J(1, 0, .)), s)
		lik  = lik + e[i] * e[i]
		lik2 = lik2 + ln(abs(f[1]))
	}
	// a perfect fit (sum e^2 = 0): R's -Inf, here the most negative number,
	// so that the first such model is selected as in R
	lik = (lik > 0 ? n * ln(lik) : -8e307)
	if (err == 2) lik = lik + 2 * lik2
	return(lik)
}

// a criterion or likelihood of a perfect fit (R's -Inf or Inf) as missing
real scalar _ets_inf(real scalar x)
{
	return(abs(x) >= 1e307 ? . : x)
}

// --------------------------------------------------------------------------
// initial states: initstate() in forecast, with decompose() and, for short
// seasonal series, a regression on a trend and one pair of Fourier terms
// --------------------------------------------------------------------------
real colvector _ets_decompose(real colvector y, real scalar m,
                              real scalar mult)
{
	real rowvector w, figure
	real colvector trend, season, seasonal, idx, v
	real scalar    n, k, o, i, j

	n = rows(y)
	w = (mod(m, 2) ? J(1, m, 1) / m : (0.5, J(1, m - 1, 1), 0.5) / m)
	k = cols(w)
	o = floor(k / 2)
	trend = J(n, 1, .)
	for (i = 1; i <= n; i++) {
		if (i + o - (k - 1) < 1 | i + o > n) continue
		trend[i] = 0
		for (j = 1; j <= k; j++) trend[i] = trend[i] + w[j] * y[i + o - (j - 1)]
	}
	season = (mult ? y :/ trend : y - trend)
	figure = J(1, m, .)
	for (i = 1; i <= m; i++) {
		idx = (i::n)
		idx = select(idx, mod(idx :- i, m) :== 0)
		v   = season[idx]
		v   = select(v, v :< .)
		figure[i] = (rows(v) ? mean(v) : .)
	}
	figure   = (mult ? figure / mean(figure') : figure :- mean(figure'))
	seasonal = J(n, 1, .)
	for (i = 1; i <= n; i++) seasonal[i] = figure[mod(i - 1, m) + 1]
	return(seasonal)
}

real rowvector _ets_initstate(real colvector y, real scalar trend,
                              real scalar season, real scalar m)
{
	real colvector seasonal, ysa, t, c
	real matrix    X
	real rowvector seas
	real scalar    n, maxn, l0, b0, a, sl, mm

	n  = rows(y)
	mm = m
	if (season) {
		if (n < 4) _error(3498, "not enough data for a seasonal model")
		if (n < 3 * m) {
			t = (1::n)
			X = (J(n, 1, 1), t, sin(2 * pi() * t / m), cos(2 * pi() * t / m))
			c = invsym(cross(X, X)) * cross(X, y)
			seasonal = (season == 1 ? y - (c[1] :+ c[2] * t)
			                        : y :/ (c[1] :+ c[2] * t))
		}
		else seasonal = _ets_decompose(y, m, season == 2)
		seas = (seasonal[2..m])'
		seas = seas[cols(seas)..1]
		if (season == 1) ysa = y - seasonal
		else {
			seas = colmax((seas \ J(1, cols(seas), 0.01)))
			if (sum(seas) > m) seas = seas / sum(seas :+ 0.01)
			ysa  = y :/ rowmax((seasonal, J(n, 1, 0.01)))
		}
	}
	else {
		mm   = 1
		seas = J(1, 0, .)
		ysa  = y
	}
	maxn = min((max((10, 2 * mm)), rows(ysa)))
	if (trend == 0) return((mean(ysa[1..maxn]), seas))
	t  = (1::maxn)
	X  = (J(maxn, 1, 1), t)
	c  = invsym(cross(X, X)) * cross(X, ysa[1..maxn])
	a  = c[1]
	sl = c[2]
	if (trend == 1) {
		l0 = a
		b0 = sl
		if (abs(l0 + b0) < 1e-8) {
			l0 = l0 * (1 + 0.001)
			b0 = b0 * (1 - 0.001)
		}
	}
	else {
		l0 = a + sl
		if (abs(l0) < 1e-8) l0 = 1e-7
		b0 = (a + 2 * sl) / l0
		l0 = l0 / b0
		if (abs(b0) > 1e10) b0 = sign(b0) * 1e10
		if (l0 < 1e-8 | b0 < 1e-8) {
			l0 = max((ysa[1], 0.001))
			b0 = max((ysa[2] / ysa[1], 0.001))
		}
	}
	return((l0, b0, seas))
}

// --------------------------------------------------------------------------
// parameter starting values, bounds and admissibility (forecast's
// initparam(), check.param() and admissible())
// --------------------------------------------------------------------------
real rowvector _ets_initparam(real scalar trend, real scalar season,
                              real scalar damped, real rowvector lower,
                              real rowvector upper, real scalar m,
                              string scalar bounds)
{
	real rowvector lo, up, par
	real scalar    alpha, beta, gamma, phi

	lo = lower
	up = upper
	if (bounds == "admissible") {
		lo[1..3] = J(1, 3, 0)
		up[1..3] = J(1, 3, 0.001)
	}
	alpha = lo[1] + 0.2 * (up[1] - lo[1]) / m
	if (alpha > 1 | alpha < 0) alpha = lo[1] + 0.002
	par = alpha
	if (trend) {
		up[2] = min((up[2], alpha))
		beta  = lo[2] + 0.1 * (up[2] - lo[2])
		if (beta < 0 | beta > alpha) beta = alpha - 0.001
		par = par, beta
	}
	if (season) {
		up[3] = min((up[3], 1 - alpha))
		gamma = lo[3] + 0.05 * (up[3] - lo[3])
		if (gamma < 0 | gamma > 1 - alpha) gamma = 1 - alpha - 0.001
		par = par, gamma
	}
	if (damped) {
		phi = lo[4] + 0.99 * (up[4] - lo[4])
		if (phi < 0 | phi > 1) phi = up[4] - 0.001
		par = par, phi
	}
	return(par)
}

real scalar _ets_admissible(real scalar alpha, real scalar beta,
                            real scalar gamma, real scalar phi, real scalar m)
{
	real rowvector P
	complex rowvector rts
	real scalar    bb

	if (phi < 0 | phi > 1 + 1e-8) return(0)
	if (gamma >= .) {
		if (alpha < 1 - 1 / phi | alpha > 1 + 1 / phi) return(0)
		if (beta < .) {
			if (beta < alpha * (phi - 1) | beta > (1 + phi) * (2 - alpha))
				return(0)
		}
	}
	else if (m > 1) {
		bb = (beta >= . ? 0 : beta)
		if (gamma < max((1 - 1 / phi - alpha, 0)) | gamma > 1 + 1 / phi - alpha)
			return(0)
		if (alpha < 1 - 1 / phi - gamma * (1 - m + phi + phi * m) / (2 * phi * m))
			return(0)
		if (bb < -(1 - phi) * (gamma / m + alpha)) return(0)
		P = (phi * (1 - alpha - gamma), alpha + bb - alpha * phi + gamma - 1,
		     J(1, m - 2, alpha + bb - alpha * phi), alpha + bb - phi, 1)
		rts = polyroots(P)
		if (cols(rts)) if (max(abs(rts)) > 1 + 1e-10) return(0)
	}
	return(1)
}

real scalar _ets_checkparam(real scalar alpha, real scalar beta,
                            real scalar gamma, real scalar phi,
                            real rowvector lower, real rowvector upper,
                            string scalar bounds, real scalar m)
{
	if (bounds != "admissible") {
		if (alpha < .) if (alpha < lower[1] | alpha > upper[1]) return(0)
		if (beta  < .) if (beta < lower[2] | beta > alpha |
		                   beta > upper[2]) return(0)
		if (phi   < .) if (phi < lower[4] | phi > upper[4]) return(0)
		if (gamma < .) if (gamma < lower[3] | gamma > 1 - alpha |
		                   gamma > upper[3]) return(0)
	}
	if (bounds != "usual") {
		if (!_ets_admissible(alpha, beta, gamma, (phi >= . ? 1 : phi), m))
			return(0)
	}
	return(1)
}

// --------------------------------------------------------------------------
// the objective (forecast's lik()): the likelihood of a parameter vector
// (alpha, beta, gamma, phi, l, b, s0..s[m-2]), Inf outside the bounds
// --------------------------------------------------------------------------
real scalar _ets_target(real rowvector par, real colvector y,
                        real scalar nstate, real scalar err,
                        real scalar trend, real scalar season,
                        real scalar damped, real rowvector lower,
                        real rowvector upper, string scalar bounds,
                        real scalar m, real scalar nmse)
{
	real scalar    k, alpha, beta, gamma, phi, np, lik, mm
	real rowvector init, seas, amse
	real colvector e, fits
	real matrix    states

	k     = 1
	alpha = par[k]
	beta  = .
	gamma = .
	phi   = .
	if (trend)  beta  = par[++k]
	if (season) gamma = par[++k]
	if (damped) phi   = par[++k]
	mm = (season ? m : 1)
	if (!_ets_checkparam(alpha, beta, gamma, phi, lower, upper, bounds, mm))
		return(.)
	np   = cols(par)
	init = par[(np - nstate + 1)..np]
	if (season) {
		init = init, mm * (season == 2) - sum(init[(2 + (trend > 0))..nstate])
		if (season == 2) {
			seas = init[(2 + (trend > 0))..cols(init)]
			if (min(seas) < 0) return(.)
		}
	}
	lik = _ets_calc(y, mm, init, err, trend, season, alpha,
	                (trend ? beta : 0), (season ? gamma : 0),
	                (damped ? phi : 1), nmse, e, fits, states, amse)
	if (lik >= .) return(.)
	if (lik < -1e10) return(-1e10)
	return(lik)
}

// --------------------------------------------------------------------------
// the Nelder-Mead minimizer of R's optim() (nmmin() in src/appl/optim.c),
// used by etsNelderMead() in forecast: abstol -Inf, intol sqrt(eps), reflection
// 1, contraction 0.5, expansion 2, at most maxit function evaluations
// --------------------------------------------------------------------------
real rowvector _ets_nmmin(real rowvector bvec, real colvector y,
                          real scalar nstate, real scalar err,
                          real scalar trend, real scalar season,
                          real scalar damped, real rowvector lower,
                          real rowvector upper, string scalar bounds,
                          real scalar m, real scalar nmse, real scalar maxit)
{
	real matrix    P
	real rowvector B
	real scalar    n, n1, C, L, H, i, j, f, funcount, convtol, size
	real scalar    oldsize, step, trystep, VH, VL, VR, calcvert, big
	real scalar    alpha, bet, gamm, intol

	big   = 1.0e+35
	alpha = 1
	bet   = 0.5
	gamm  = 2
	intol = sqrt(epsilon(1))
	n  = cols(bvec)
	B  = bvec
	P  = J(n + 1, n + 2, 0)
	f  = _ets_target(B, y, nstate, err, trend, season, damped, lower, upper,
	                 bounds, m, nmse)
	if (f >= .) return(J(1, n, .))
	funcount = 1
	convtol  = intol * (abs(f) + intol)
	n1 = n + 1
	C  = n + 2
	P[n1, 1] = f
	for (i = 1; i <= n; i++) P[i, 1] = B[i]
	L    = 1
	size = 0
	step = 0
	for (i = 1; i <= n; i++) if (0.1 * abs(B[i]) > step) step = 0.1 * abs(B[i])
	if (step == 0) step = 0.1
	for (j = 2; j <= n1; j++) {
		for (i = 1; i <= n; i++) P[i, j] = B[i]
		trystep = step
		while (P[j - 1, j] == B[j - 1]) {
			P[j - 1, j] = B[j - 1] + trystep
			trystep = trystep * 10
		}
		size = size + trystep
	}
	oldsize  = size
	calcvert = 1
	do {
		if (calcvert) {
			for (j = 1; j <= n1; j++) {
				if (j != L) {
					for (i = 1; i <= n; i++) B[i] = P[i, j]
					f = _ets_target(B, y, nstate, err, trend, season, damped,
					                lower, upper, bounds, m, nmse)
					if (f >= .) f = big
					funcount++
					P[n1, j] = f
				}
			}
			calcvert = 0
		}
		VL = P[n1, L]
		VH = VL
		H  = L
		for (j = 1; j <= n1; j++) {
			if (j != L) {
				f = P[n1, j]
				if (f < VL) {
					L  = j
					VL = f
				}
				if (f > VH) {
					H  = j
					VH = f
				}
			}
		}
		if (VH <= VL + convtol) break
		for (i = 1; i <= n; i++) {
			f = -P[i, H]
			for (j = 1; j <= n1; j++) f = f + P[i, j]
			P[i, C] = f / n
		}
		for (i = 1; i <= n; i++)
			B[i] = (1 + alpha) * P[i, C] - alpha * P[i, H]
		f = _ets_target(B, y, nstate, err, trend, season, damped, lower,
		                upper, bounds, m, nmse)
		if (f >= .) f = big
		funcount++
		VR = f
		if (VR < VL) {
			P[n1, C] = f
			for (i = 1; i <= n; i++) {
				f       = gamm * B[i] + (1 - gamm) * P[i, C]
				P[i, C] = B[i]
				B[i]    = f
			}
			f = _ets_target(B, y, nstate, err, trend, season, damped, lower,
			                upper, bounds, m, nmse)
			if (f >= .) f = big
			funcount++
			if (f < VR) {
				for (i = 1; i <= n; i++) P[i, H] = B[i]
				P[n1, H] = f
			}
			else {
				for (i = 1; i <= n; i++) P[i, H] = P[i, C]
				P[n1, H] = VR
			}
		}
		else {
			if (VR < VH) {
				for (i = 1; i <= n; i++) P[i, H] = B[i]
				P[n1, H] = VR
			}
			for (i = 1; i <= n; i++)
				B[i] = (1 - bet) * P[i, H] + bet * P[i, C]
			f = _ets_target(B, y, nstate, err, trend, season, damped, lower,
			                upper, bounds, m, nmse)
			if (f >= .) f = big
			funcount++
			if (f < P[n1, H]) {
				for (i = 1; i <= n; i++) P[i, H] = B[i]
				P[n1, H] = f
			}
			else if (VR >= VH) {
				calcvert = 1
				size     = 0
				for (j = 1; j <= n1; j++) {
					if (j != L) {
						for (i = 1; i <= n; i++) {
							P[i, j] = bet * (P[i, j] - P[i, L]) + P[i, L]
							size    = size + abs(P[i, j] - P[i, L])
						}
					}
				}
				if (size < oldsize) oldsize = size
				else break
			}
		}
	} while (funcount <= maxit)
	return(P[1..n, L]')
}

// --------------------------------------------------------------------------
// one model (forecast's etsmodel())
// --------------------------------------------------------------------------
struct _ets_fit scalar _ets_model(real colvector y, real scalar err,
                                  real scalar trend, real scalar season,
                                  real scalar damped, real rowvector lower,
                                  real rowvector upper, string scalar bounds,
                                  real scalar freq, real scalar nmse)
{
	struct _ets_fit scalar fit
	real rowvector par, init, amse
	real scalar    m, k, nstate, np, ny, npar

	fit.err    = err
	fit.trend  = trend
	fit.season = season
	fit.damped = damped
	fit.ok     = 0
	m      = (season ? freq : 1)
	fit.m  = m
	ny     = rows(y)
	fit.n  = ny
	par    = _ets_initparam(trend, season, damped, lower, upper, m, bounds)
	init   = _ets_initstate(y, trend, season, m)
	nstate = cols(init)
	npar   = cols(par)
	par    = par, init
	np     = cols(par)
	if (np >= ny - 1) return(fit)
	par = _ets_nmmin(par, y, nstate, err, trend, season, damped, lower, upper,
	                 bounds, m, nmse, 2000)
	if (par[1] >= .) return(fit)
	k = 1
	fit.alpha = par[k]
	fit.beta  = (trend  ? par[++k] : .)
	fit.gamma = (season ? par[++k] : .)
	fit.phi   = (damped ? par[++k] : .)
	init = par[(np - nstate + 1)..np]
	if (season)
		init = init, m * (season == 2) - sum(init[(2 + (trend > 0))..nstate])
	fit.par  = par
	fit.init = init
	fit.lik  = _ets_calc(y, m, init, err, trend, season, fit.alpha,
	                     (trend ? fit.beta : 0), (season ? fit.gamma : 0),
	                     (damped ? fit.phi : 1), nmse, fit.e, fit.fits,
	                     fit.states, amse)
	if (fit.lik >= .) return(fit)
	fit.np     = np + 1
	fit.loglik = -0.5 * fit.lik
	fit.aic    = fit.lik + 2 * fit.np
	fit.bic    = fit.lik + ln(ny) * fit.np
	fit.aicc   = fit.aic + 2 * fit.np * (fit.np + 1) / (ny - fit.np - 1)
	fit.mse    = amse[1]
	fit.amse   = mean(amse')
	fit.sigma2 = sum(fit.e :^ 2) / (ny - np)
	fit.ok     = 1
	return(fit)
}

// --------------------------------------------------------------------------
// point forecasts and their variances (forecast's class1(), class2(),
// class3()); as in forecast.ets(), the other models (a multiplicative trend,
// or additive errors with a multiplicative season) have point forecasts only
// (R simulates their intervals)
// --------------------------------------------------------------------------
real matrix _ets_class1(real scalar h, real rowvector last, real scalar trend,
                        real scalar season, real scalar damped, real scalar m,
                        real scalar sigma2, real scalar alpha,
                        real scalar beta, real scalar gamma, real scalar phi)
{
	real scalar    p, i
	real rowvector Hm, mu, cj, vr
	real matrix    F, G, Fj

	p  = cols(last)
	Hm = J(1, p, 0)
	Hm[1] = 1
	if (season == 1) Hm[p] = 1
	if (trend == 1)  Hm[2] = (damped ? phi : 1)
	F  = J(p, p, 0)
	F[1, 1] = 1
	if (trend == 1) {
		F[1, 2] = (damped ? phi : 1)
		F[2, 2] = (damped ? phi : 1)
	}
	if (season == 1) {
		F[p - m + 1, p] = 1
		if (m > 1) F[|p - m + 2, p - m + 1 \ p, p - 1|] = I(m - 1)
	}
	G = J(p, 1, 0)
	G[1] = alpha
	if (trend == 1)  G[2] = beta
	// as forecast's class1(): gamma in the third state (the first seasonal
	// state with a trend, the second without one)
	if (season == 1) G[3] = gamma
	mu = J(1, h, .)
	cj = J(1, max((h - 1, 1)), 0)
	Fj = I(p)
	for (i = 1; i <= h - 1; i++) {
		mu[i] = Hm * Fj * last'
		cj[i] = Hm * Fj * G
		Fj    = Fj * F
	}
	mu[h] = Hm * Fj * last'
	vr = (h > 1 ? sigma2 * (1, 1 :+ runningsum(cj[1..h-1] :^ 2)) : sigma2)
	return((mu \ vr \ (cj, 0)[1..h]))
}

real matrix _ets_class2(real scalar h, real rowvector last, real scalar trend,
                        real scalar season, real scalar damped, real scalar m,
                        real scalar sigma2, real scalar alpha,
                        real scalar beta, real scalar gamma, real scalar phi)
{
	real matrix    T
	real rowvector mu, cj, theta
	real scalar    j, k

	T  = _ets_class1(h, last, trend, season, damped, m, sigma2, alpha, beta,
	                 gamma, phi)
	mu = T[1, .]
	cj = T[3, .]
	theta = J(1, h, 0)
	theta[1] = mu[1]^2
	for (j = 2; j <= h; j++) {
		theta[j] = mu[j]^2
		for (k = 1; k <= j - 1; k++)
			theta[j] = theta[j] + sigma2 * cj[k]^2 * theta[j - k]
	}
	return((mu \ (1 + sigma2) * theta - mu :^ 2))
}

real matrix _ets_class3(real scalar h, real rowvector last, real scalar trend,
                        real scalar damped, real scalar m, real scalar sigma2,
                        real scalar alpha, real scalar beta, real scalar gamma,
                        real scalar phi)
{
	real scalar    p, i
	real matrix    H1, H2, F1, G1, F2, G2, Mh, Vh, H21, F21, G21, K, vM
	real rowvector mu, vr

	p  = cols(last)
	H1 = J(1, 1 + (trend > 0), 1)
	H2 = (J(1, m - 1, 0), 1)
	if (trend == 0) {
		F1 = 1
		G1 = alpha
	}
	else {
		F1 = (1, 1 \ 0, (damped ? phi : 1))
		G1 = (alpha, alpha \ beta, beta)
	}
	F2 = (J(1, m - 1, 0), 1 \ I(m - 1), J(m - 1, 1, 0))
	G2 = J(m, m, 0)
	G2[1, m] = gamma
	Mh  = last[1..(p - m)]' * last[(p - m + 1)..p]
	Vh  = J(rows(Mh) * cols(Mh), rows(Mh) * cols(Mh), 0)
	H21 = H2 # H1
	F21 = F2 # F1
	G21 = G2 # G1
	K   = (G2 # F1) + (F2 # G1)
	mu  = J(1, h, .)
	vr  = J(1, h, .)
	for (i = 1; i <= h; i++) {
		mu[i] = H1 * Mh * H2'
		vr[i] = (1 + sigma2) * H21 * Vh * H21' + sigma2 * mu[i]^2
		vM    = vec(Mh)
		Vh    = F21 * Vh * F21' + sigma2 * (F21 * Vh * G21' + G21 * Vh * F21' +
		        K * (Vh + vM * vM') * K' + sigma2 * G21 * (3 * Vh +
		        2 * vM * vM') * G21')
		Mh    = F1 * Mh * F2' + G1 * Mh * G2' * sigma2
	}
	return((mu \ vr))
}

real matrix _ets_forecast(struct _ets_fit scalar fit, real scalar h)
{
	real rowvector last, s
	real scalar    p, k

	last = fit.states[rows(fit.states), .]
	if (fit.trend == 2 | (fit.err == 1 & fit.season == 2)) {
		// states: level, the trend (if any), then the seasons
		p = cols(last)
		k = 1 + (fit.trend > 0)
		s = (fit.season ? last[(k + 1)..p] : J(1, 0, .))
		return((_ets_fcast(last[1], (fit.trend ? last[2] : 0), s, fit.m,
		                   fit.trend, fit.season,
		                   (fit.damped ? fit.phi : 1), h) \ J(1, h, .)))
	}
	if (fit.err == 1)
		return(_ets_class1(h, last, fit.trend, fit.season, fit.damped, fit.m,
		       fit.sigma2, fit.alpha, fit.beta, fit.gamma, fit.phi)[1..2, .])
	if (fit.season != 2)
		return(_ets_class2(h, last, fit.trend, fit.season, fit.damped, fit.m,
		       fit.sigma2, fit.alpha, fit.beta, fit.gamma, fit.phi))
	return(_ets_class3(h, last, fit.trend, fit.damped, fit.m, fit.sigma2,
	       fit.alpha, fit.beta, fit.gamma, fit.phi))
}

// --------------------------------------------------------------------------
// the model space and selection (forecast's ets()), and the results in Stata
// --------------------------------------------------------------------------
string scalar _ets_label(real scalar err, real scalar trend,
                         real scalar damped, real scalar season)
{
	return(("A", "M")[err] + ("N", "A", "M")[trend + 1] + (damped ? "d" : "") +
	       ("N", "A", "M")[season + 1])
}

void _etsauto_run(string scalar yvar, string scalar tvar, string scalar touse,
                  string scalar model, real scalar damped, string scalar ic,
                  string scalar bounds, real scalar additive,
                  real scalar mtrend, real scalar restrict,
                  real rowvector lower, real rowvector upper,
                  real scalar freq, real scalar nmse, real scalar h,
                  real scalar level, real scalar trace, string scalar bname,
                  string scalar mname, string scalar iname,
                  string scalar lname, string scalar fname)
{
	struct _ets_fit scalar fit, best
	real colvector   y, t, o, v
	real rowvector   E, T, S, D, fic, last, tt
	real matrix      M, Mr, FC
	string rowvector names, rn
	string scalar    es, ts, ss
	real scalar      m, n, i, j, k, l, pos, bestic, z, npars, found, idx
	real scalar      tmax, delta, bestrow

	y = st_data(., yvar, touse)
	t = st_data(., tvar, touse)
	o = order(t, 1)
	y = y[o]
	t = t[o]
	n = rows(y)
	if (hasmissing(y)) _error(416, "missing values in the sample")
	if (any(upper :< lower)) _error(198, "lower limits must be less than upper limits")
	m  = max((1, freq))
	es = substr(model, 1, 1)
	ts = substr(model, 2, 1)
	ss = substr(model, 3, 1)
	if (m < 1 | n <= m) ss = "N"
	if (m == 1) {
		if (ss == "A" | ss == "M") _error(459, "nonseasonal data")
		ss = "N"
	}
	if (m > 24) {
		if (ss == "A" | ss == "M") _error(459, "frequency too high")
		if (ss == "Z") {
			printf("{txt}note: seasonal periods above 24 are not supported;" +
			       " seasonality is ignored\n")
			ss = "N"
		}
	}
	if (restrict) {
		if ((es == "A" & (ts == "M" | ss == "M")) |
		    (es == "M" & ts == "M" & ss == "A") |
		    (additive & (es == "M" | ts == "M" | ss == "M")))
			_error(459, "forbidden model combination")
	}
	pos = (min(y) > 0)
	if (!pos & es == "M")
		_error(459, "inappropriate model for data with negative or zero values")
	if (damped == 1 & ts == "N") _error(459, "forbidden model combination")
	if (max(y) == min(y)) _error(459, "the series is constant")
	npars = 2 + 2 * (ts == "A" | ts == "M") + m * (ss == "A" | ss == "M") +
	        (damped < . ? damped : 0)
	if (n <= npars + 4) _error(2001, "not enough observations")
	E = (es == "Z" ? (1, 2) : (es == "A" ? 1 : 2))
	T = (ts == "Z" ? (mtrend ? (0, 1, 2) : (0, 1)) :
	    (ts == "N" ? 0 : (ts == "A" ? 1 : 2)))
	S = (ss == "Z" ? (0, 1, 2) : (ss == "N" ? 0 : (ss == "A" ? 1 : 2)))
	D = (damped >= . ? (1, 0) : damped)
	bestic  = .
	bestrow = .
	found   = 0
	M       = J(0, 14, .)
	Mr      = J(0, 4, .)
	rn      = J(1, 0, "")
	idx     = (ic == "aicc" ? 1 : (ic == "aic" ? 2 : 3))
	if (trace) printf("\n{txt} Fitting models:\n\n")
	for (i = 1; i <= cols(E); i++) for (j = 1; j <= cols(T); j++)
	for (k = 1; k <= cols(S); k++) for (l = 1; l <= cols(D); l++) {
		if (T[j] == 0 & D[l]) continue
		if (restrict) {
			if (E[i] == 1 & (T[j] == 2 | S[k] == 2)) continue
			if (E[i] == 2 & T[j] == 2 & S[k] == 1) continue
			if (additive & (E[i] == 2 | T[j] == 2 | S[k] == 2)) continue
		}
		if (!pos & E[i] == 2) continue
		fit = _ets_model(y, E[i], T[j], S[k], D[l], lower, upper, bounds, m,
		                 nmse)
		if (trace) printf("{txt} ETS(%s,%s%s,%s) : %s\n", ("A", "M")[E[i]],
		                  ("N", "A", "M")[T[j] + 1], (D[l] ? "d" : ""),
		                  ("N", "A", "M")[S[k] + 1], (!fit.ok ? "Inf" :
		                  strofreal((fit.aicc, fit.aic, fit.bic)[idx],
		                  "%12.0g")))
		if (!fit.ok) continue
		fic = (fit.aicc, fit.aic, fit.bic)
		// columns as r(models) of arimaauto: LLF, AIC, SIC (BIC), AICc
		M   = M \ (E[i], T[j], D[l], S[k], fit.alpha, fit.beta, fit.gamma,
		           fit.phi, _ets_inf(fit.loglik), _ets_inf(fit.aic),
		           _ets_inf(fit.bic), _ets_inf(fit.aicc), fit.sigma2, fit.np)
		rn  = rn, _ets_label(E[i], T[j], D[l], S[k])
		// the criteria before a perfect fit is stored as missing
		Mr  = Mr \ (fit.loglik, fit.aic, fit.bic, fit.aicc)
		if (fic[idx] < . & fic[idx] < bestic) {
			best    = fit
			bestic  = fic[idx]
			bestrow = rows(M)
			found   = 1
		}
	}
	if (!found) _error(430, "no model able to be fitted")
	if (trace) printf("\n{txt} Best model: %s\n", rn[bestrow])
	// the rows of the maximum LLF and of the minimum criteria
	for (j = 9; j <= 12; j++) {
		v = Mr[., j - 8]
		z = (j == 9 ? max(v) : min(v))
		st_local("_ets_" + ("maxllf", "minaic", "minsic", "minaicc")[j - 8],
		         (z < . ? strofreal(selectindex(v :== z)[1]) : "."))
	}
	st_local("_ets_bestmodel", strofreal(bestrow))
	// the best model in Stata
	names = "alpha"
	if (best.trend)  names = names, "beta"
	if (best.season) names = names, "gamma"
	if (best.damped) names = names, "phi"
	names = names, "l"
	if (best.trend)  names = names, "b"
	if (best.season) names = names, "s" :+ strofreal(0..(best.m - 2))
	st_matrix(bname, best.par)
	st_matrixcolstripe(bname, (J(cols(names), 1, ""), names'))
	st_matrix(mname, M)
	st_matrixrowstripe(mname, (J(cols(rn), 1, ""), rn'))
	st_matrixcolstripe(mname, (J(14, 1, ""), ("error", "trend", "damped",
		"season", "alpha", "beta", "gamma", "phi", "LLF", "AIC", "SIC",
		"AICc", "sigma2", "k")'))
	names = "l"
	if (best.trend)  names = names, "b"
	if (best.season) names = names, "s" :+ strofreal(1..best.m)
	st_matrix(iname, best.init)
	st_matrixcolstripe(iname, (J(cols(names), 1, ""), names'))
	last = best.states[rows(best.states), .]
	st_matrix(lname, last)
	st_matrixcolstripe(lname, (J(cols(names), 1, ""), names'))
	st_local("_ets_ll",     strofreal(_ets_inf(best.loglik), "%21.0g"))
	st_local("_ets_aic",    strofreal(_ets_inf(best.aic),    "%21.0g"))
	st_local("_ets_aicc",   strofreal(_ets_inf(best.aicc),   "%21.0g"))
	st_local("_ets_bic",    strofreal(_ets_inf(best.bic),    "%21.0g"))
	st_local("_ets_sigma2", strofreal(best.sigma2, "%21.0g"))
	st_local("_ets_mse",    strofreal(best.mse,    "%21.0g"))
	st_local("_ets_amse",   strofreal(best.amse,   "%21.0g"))
	st_local("_ets_k",      strofreal(best.np))
	st_local("_ets_period", strofreal(m))      // the frequency, as R's $m
	st_local("_ets_alpha",  strofreal(best.alpha,  "%21.0g"))
	st_local("_ets_beta",   strofreal(best.beta,   "%21.0g"))
	st_local("_ets_gamma",  strofreal(best.gamma,  "%21.0g"))
	st_local("_ets_phi",    strofreal(best.phi,    "%21.0g"))
	st_local("_ets_error",  ("A", "M")[best.err])
	st_local("_ets_trend",  ("N", "A", "M")[best.trend + 1])
	st_local("_ets_season", ("N", "A", "M")[best.season + 1])
	st_local("_ets_damped", (best.damped ? "true" : "false"))
	st_local("_ets_method", "ETS(" + ("A", "M")[best.err] + "," +
	         ("N", "A", "M")[best.trend + 1] + (best.damped ? "d" : "") + "," +
	         ("N", "A", "M")[best.season + 1] + ")")
	// forecasts with prediction intervals
	if (h > 0) {
		FC    = _ets_forecast(best, h)
		z     = invnormal(0.5 + level / 200)
		tmax  = t[n]
		delta = (n > 1 ? t[2] - t[1] : 1)
		tt    = tmax :+ (1..h) * delta
		FC    = ((1..h)', tt', FC[1, .]', (FC[1, .] - z * sqrt(FC[2, .]))',
		         (FC[1, .] + z * sqrt(FC[2, .]))')
		st_matrix(fname, FC)
		st_matrixcolstripe(fname, (J(5, 1, ""),
		                           ("step", "time", "mean", "lower", "upper")'))
	}
}

// --------------------------------------------------------------------------
// predict: one-step fitted values and residuals in the sample, point
// forecasts after it
// --------------------------------------------------------------------------
void _etsauto_predict(string scalar yvar, string scalar tvar,
                      string scalar newvar, string scalar touse,
                      real scalar type, real scalar level,
                      string scalar vtype)
{
	struct _ets_fit scalar fit
	real rowvector init, last, amse, f, sd
	real matrix    FC
	real colvector y, t, e, fits, sel, out, tv
	real matrix    states
	real scalar    err, trend, season, damped, m, alpha, beta, gamma, phi
	real scalar    tmin, tmax, delta, i, k, n, h, z, resid, nok, full
	real colvector o, ts

	err    = (st_global("e(error)") == "M" ? 2 : 1)
	trend  = strpos("NAM", st_global("e(trend)")) - 1
	season = strpos("NAM", st_global("e(season)")) - 1
	damped = (st_global("e(damped)") == "true")
	m      = st_numscalar("e(period)")
	alpha  = st_numscalar("e(alpha)")
	beta   = st_numscalar("e(beta)")
	gamma  = st_numscalar("e(gamma)")
	phi    = st_numscalar("e(phi)")
	tmin   = st_numscalar("e(tmin)")
	tmax   = st_numscalar("e(tmax)")
	delta  = st_numscalar("e(tdelta)")
	init   = st_matrix("e(initstate)")
	last   = st_matrix("e(laststate)")
	tv     = st_data(., tvar)
	sel    = (tv :>= tmin) :& (tv :<= tmax)
	y      = select(st_data(., yvar), sel)
	t      = select(tv, sel)
	o      = order(t, 1)
	y      = y[o]
	// a changed sample: the recursions up to the first missing observation
	// of the estimation sample (no forecasts after the sample)
	nok    = round((tmax - tmin) / delta) + 1
	full   = 1
	if (rows(y) != nok | hasmissing(y)) {
		full = 0
		ts   = sort(select(tv, sel), 1)
		for (k = 1; k <= rows(y); k++) {
			if (round((ts[k] - tmin) / delta) + 1 != k | y[k] >= .) break
		}
		nok = k - 1
		if (nok < 1) {
			errprintf("the estimation sample has changed: its first" +
			          " observation is missing\n")
			exit(459)
		}
		y = y[|1\nok|]
	}
	(void) _ets_calc(y, (season ? m : 1), init, err, trend, season, alpha,
	                 (trend ? beta : 0), (season ? gamma : 0),
	                 (damped ? phi : 1), 1, e, fits, states, amse)
	t      = sort(t, 1)
	n      = st_nobs()
	out    = J(n, 1, .)
	h      = max((1, ceil((max(tv) - tmax) / delta)))
	// the forecast mean of forecast() in R (with the expectation of the
	// class 3 models, not only the point forecast)
	fit.err    = err
	fit.trend  = trend
	fit.season = season
	fit.damped = damped
	fit.m      = (season ? m : 1)
	fit.alpha  = alpha
	fit.beta   = beta
	fit.gamma  = gamma
	fit.phi    = phi
	fit.sigma2 = st_numscalar("e(sigma2)")
	fit.states = last
	FC         = _ets_forecast(fit, h)
	f          = FC[1, .]
	sd         = sqrt(FC[2, .])
	z          = invnormal(0.5 + level / 200)
	resid      = (type == 1)
	for (i = 1; i <= n; i++) {
		if (tv[i] >= .) continue
		if (tv[i] >= tmin & tv[i] <= tmax) {
			// in the sample: fitted values or residuals (no intervals)
			if (type <= 1) {
				k = round((tv[i] - tmin) / delta) + 1
				if (k <= nok) out[i] = (resid ? e[k] : fits[k])
			}
		}
		else if (tv[i] > tmax & !resid & full) {
			k = round((tv[i] - tmax) / delta)
			if (k >= 1 & k <= h) {
				if (type == 0)      out[i] = f[k]
				else if (type == 2) out[i] = sd[k]
				else if (type == 3) out[i] = f[k] - z * sd[k]
				else                out[i] = f[k] + z * sd[k]
			}
		}
	}
	(void) st_addvar((vtype != "" ? vtype : "double"), newvar)
	st_store(., newvar, touse, select(out, st_data(., touse)))
}
end
