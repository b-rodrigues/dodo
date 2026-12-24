*! version 0.3.0  19dec2026  Eric A. Booth, Sr Researcher, Texas 2036
*! rateshrink: empirical-Bayes shrinkage for noisy small-denominator rates
*! Methods paper: Field, Malone, Dong, Booth, and Hastings (2026),
*!   "Rethinking 'signal-to-noise': a coherent beta-binomial reliability
*!   formulation for assessing quality measures," Health Services and
*!   Outcomes Research Methodology, https://doi.org/10.1007/s10742-026-00403-x
* version 16.0: needs only invibeta()/invgammap() and standard syntax
* machinery, all available since well before Stata 16.
* 0.3.0  19dec2026  method(ml) fits the prior by maximum likelihood (beta-binomial
*                   for ebbeta, negative binomial for ebgamma), as the paper's R
*                   code does; method(mm), the method of moments, stays the
*                   default; prior(# #) supplies alpha and beta; r(M), r(sd),
*                   r(method), r(floor), r(fallback), and with method(ml) r(ll)
*                   and r(converged); a note for fewer than 20 units
* 0.2.1  19dec2026  the floor on the between-unit variance is relative (1e-6 times
*                   pbar(1 - pbar) for ebbeta, 1e-6 times rbar^2 for ebgamma);
*                   ebbeta data with all zero (or all full) counts exit 459; a
*                   note when the floor applies; whole-number id() in full
* 0.2.0  11dec2026  options from the published paper (Field, Malone, Dong, Booth,
*                   and Hastings 2026): adams() writes the Adams (2009) signal-
*                   to-noise reliability; threshold() with pbelow() writes each
*                   unit's posterior probability of a true rate below the
*                   threshold; minrel() reports the caseload that reaches a
*                   target reliability, n >= M*rel/(1 - rel)
* 0.1.3  09dec2026  rel() needs a name of its own
* 0.1.2  09nov2026  ci() takes values between 0 and 100
* 0.1.1  06jul2026  first public release
program define rateshrink, rclass
    version 16.0
    syntax [if] [in], Success(varname numeric) Denominator(varname numeric) ///
        GENerate(name) [TYpe(string) CI(string) ID(varname) REL(name) ///
        ADAMS(name) THReshold(string) PBELow(name) MINRel(string) ///
        METHod(string) PRIor(string)]

    * ---- option checks -------------------------------------------------
    if "`type'" == "" local type "ebbeta"
    local type = lower("`type'")
    if !inlist("`type'", "ebbeta", "ebgamma") {
        display as error "type() must be {bf:ebbeta} or {bf:ebgamma}; " ///
            "you specified type(`type')"
        exit 198
    }

    * ---- how the prior is obtained: mm (moments), ml, or prior(# #) -----
    local method = lower(strtrim(`"`method'"'))
    if `"`prior'"' != "" {
        if "`method'" != "" {
            display as error "prior() supplies alpha and beta, so method() does not apply; specify one or the other"
            exit 198
        }
        local np : word count `prior'
        if `np' != 2 {
            display as error "prior() takes two numbers, alpha and beta, both greater than 0, e.g. prior(31.53 47.53)"
            exit 198
        }
        tokenize `"`prior'"'
        forvalues j = 1/2 {
            capture confirm number ``j''
            if _rc {
                display as error "prior() takes two numbers, alpha and beta, both greater than 0, e.g. prior(31.53 47.53)"
                exit 198
            }
            if !(``j'' > 0 & ``j'' < .) {
                display as error "prior() takes two numbers, alpha and beta, both greater than 0, e.g. prior(31.53 47.53)"
                exit 198
            }
        }
        local pa = `1'
        local pb = `2'
        local method "prior"
    }
    else {
        if "`method'" == "" local method "mm"
        if !inlist("`method'", "mm", "ml") {
            display as error "method() must be {bf:mm} (method of moments) or {bf:ml} (maximum likelihood); " ///
                "you specified method(`method')"
            exit 198
        }
    }

    if "`rel'" != "" {
        if "`type'" == "ebgamma" {
            display as error "rel() requires type(ebbeta): the Beta-binomial " ///
                "reliability n/(n + alpha + beta) is defined under the " ///
                "Beta-binomial model, not the Poisson-gamma model"
            exit 198
        }
        confirm new variable `rel'
    }

    * ---- options defined only under the Beta-binomial model -------------
    foreach o in adams pbelow {
        if "``o''" != "" {
            if "`type'" == "ebgamma" {
                display as error "`o'() requires type(ebbeta): it is defined " ///
                    "under the Beta-binomial model"
                exit 198
            }
            confirm new variable ``o''
        }
    }
    if "`type'" == "ebgamma" & (`"`threshold'"' != "" | `"`minrel'"' != "") {
        display as error "threshold() and minrel() require type(ebbeta)"
        exit 198
    }
    if ("`pbelow'" != "") != (`"`threshold'"' != "") {
        display as error "pbelow() and threshold() go together: pbelow(newvar) " ///
            "names the probability, threshold(#) sets the rate it is below"
        exit 198
    }
    if `"`threshold'"' != "" {
        capture confirm number `threshold'
        if _rc | `"`threshold'"' == "." {
            display as error "threshold() must be a rate strictly between 0 and 1, e.g. threshold(0.2)"
            exit 198
        }
        if `threshold' <= 0 | `threshold' >= 1 {
            display as error "threshold() must be a rate strictly between 0 and 1, e.g. threshold(0.2)"
            exit 198
        }
    }
    if `"`minrel'"' != "" {
        capture confirm number `minrel'
        if _rc | `"`minrel'"' == "." {
            display as error "minrel() must be a reliability strictly between 0 and 1, e.g. minrel(0.7)"
            exit 198
        }
        if `minrel' <= 0 | `minrel' >= 1 {
            display as error "minrel() must be a reliability strictly between 0 and 1, e.g. minrel(0.7)"
            exit 198
        }
    }

    confirm new variable `generate'
    local haveci = (`"`ci'"' != "")
    if "`rel'" != "" {
        if "`rel'" == "`generate'" | ///
            ("`haveci'" == "1" & inlist("`rel'", "`generate'_lb", "`generate'_ub")) {
            display as error "rel() must name a variable other than generate() and its _lb and _ub bounds"
            exit 198
        }
    }
    if `haveci' {
        capture confirm number `ci'
        if _rc {
            display as error "ci() must be a number, a level strictly between 0 and 100, e.g. ci(95)"
            exit 198
        }
        if `ci' <= 0 | `ci' >= 100 {
            display as error "ci() must be a level strictly between 0 and 100, e.g. ci(95)"
            exit 198
        }
        confirm new variable `generate'_lb
        confirm new variable `generate'_ub
        local plo = (1 - `ci'/100)/2
        local phi = 1 - `plo'
    }
    local newnames `generate' `rel' `adams' `pbelow'
    if `haveci' local newnames `newnames' `generate'_lb `generate'_ub
    local dups : list dups newnames
    if "`dups'" != "" {
        display as error "generate(), rel(), adams(), pbelow(), and the _lb and _ub " ///
            "bounds must all name different variables (repeated: `dups')"
        exit 198
    }

    * ---- sample --------------------------------------------------------
    marksample touse, novarlist
    markout `touse' `success' `denominator'
    quietly count if `touse'
    local N = r(N)
    if "`method'" == "prior" & `N' < 1 {
        display as error "no units with nonmissing success() and denominator()"
        exit 2000
    }
    if "`method'" != "prior" & `N' < 2 {
        display as error "at least 2 units with nonmissing success() and denominator() are required"
        exit 2001
    }

    * ---- data validity -------------------------------------------------
    capture assert `success' >= 0 if `touse'
    if _rc {
        display as error "success() contains negative values"
        exit 459
    }
    capture assert `denominator' > 0 if `touse'
    if _rc {
        display as error "denominator() must be strictly positive for every unit"
        exit 459
    }
    if "`type'" == "ebbeta" {
        capture assert `success' <= `denominator' if `touse'
        if _rc {
            display as error "success() exceeds denominator() for at least one unit; " ///
                "for event rates with exposure denominators use type(ebgamma)"
            exit 459
        }
    }

    tempvar praw
    quietly generate double `praw' = `success'/`denominator' if `touse'

    * ---- the prior -----------------------------------------------------
    * floor = 1 when no between-unit variance is detectable and the prior is
    * set at the floor; fallback = 1 when ebbeta falls back to Beta(1, 1)
    local floor 0
    local fallback 0
    if "`method'" == "prior" {
        local a = `pa'
        local b = `pb'
    }
    else if "`type'" == "ebbeta" {
        * Beta-binomial: prior Beta(a,b) for proportions.
        * tau2 = between-unit variance of true rates, estimated as the raw
        * variance of the observed proportions minus the average binomial
        * sampling variance at the grand mean.
        quietly summarize `praw' if `touse'
        local pbar = r(mean)
        local s2   = r(Var)
        if `pbar' <= 0 {
            display as error "all success() counts are zero; nothing to shrink"
            exit 459
        }
        if `pbar' >= 1 {
            display as error "success() equals denominator() for every unit; nothing to shrink"
            exit 459
        }
        tempvar sampv
        quietly generate double `sampv' = `pbar'*(1 - `pbar')/`denominator' if `touse'
        quietly summarize `sampv' if `touse', meanonly
        local tau2 = `s2' - r(mean)
        * floor relative to the largest possible variance at this mean, so
        * a small but real variance of a rare-event rate is kept as is;
        * the floor caps the prior sample size M near 1e6
        local tau2min = 1e-6*`pbar'*(1 - `pbar')
        if `tau2' < `tau2min' {
            if "`method'" == "mm" display as text "note: no detectable " ///
                "between-unit variance; rates shrink almost fully to the grand mean"
            local tau2 = `tau2min'
            local floor 1
        }
        local M = `pbar'*(1 - `pbar')/`tau2' - 1
        if `M' <= 0 | missing(`M') {
            if "`method'" == "mm" display as text "note: between-unit variance " ///
                "too large to identify a moment-based prior; falling back to a " ///
                "uniform prior (alpha=1, beta=1)"
            local a = 1
            local b = 1
            local fallback 1
        }
        else {
            local a = `M'*`pbar'
            local b = `M'*(1 - `pbar')
        }
    }
    else {
        * Poisson-gamma: prior Gamma(a, rate b) for event rates with
        * exposure denominators.  Grand rate is exposure-weighted
        * (total events / total exposure); the between-unit variance
        * estimator subtracts the expected Poisson sampling variance
        * from the exposure-weighted variance of the raw rates
        * (Marshall 1991 moment estimator).
        quietly summarize `success' if `touse', meanonly
        local sumy = r(sum)
        quietly summarize `denominator' if `touse', meanonly
        local sumE = r(sum)
        local Ebar = r(mean)
        local rbar = `sumy'/`sumE'
        if `rbar' <= 0 {
            display as error "all success() counts are zero; nothing to shrink"
            exit 459
        }
        tempvar wdev2
        quietly generate double `wdev2' = ///
            `denominator'*(`praw' - `rbar')^2 if `touse'
        quietly summarize `wdev2' if `touse', meanonly
        local s2w  = r(sum)/`sumE'
        local tau2 = `s2w' - `rbar'/`Ebar'
        * floor relative to the squared grand rate, so the result does not
        * depend on the units of the exposure; it caps alpha at 1e6
        local tau2min = 1e-6*`rbar'^2
        if `tau2' < `tau2min' | missing(`tau2') {
            if "`method'" == "mm" display as text "note: no detectable " ///
                "between-unit variance; rates shrink almost fully to the grand rate"
            local tau2 = `tau2min'
            local floor 1
        }
        local b = `rbar'/`tau2'
        local a = `rbar'*`b'
    }

    * ---- maximum likelihood (method(ml)) ---------------------------------
    * Beta-binomial (ebbeta) or negative binomial (ebgamma) marginal
    * likelihood.  The score for between-unit variance at the boundary
    * (Tarone 1979 for ebbeta, the negative binomial score for ebgamma)
    * first decides whether the maximum is at "no between-unit variance".
    * Otherwise the profile likelihood over the prior size is searched on a
    * grid and by golden section (the prior mean is solved exactly at each
    * size), and Newton steps with analytic derivatives finish the fit.
    if "`method'" == "ml" {
        local t = cond("`type'" == "ebbeta", 1, 2)
        quietly mata: _rs_ml("`success'", "`denominator'", "`touse'", `t')
        local floor 0
        local fallback 0
        local converged 0
        if "`ml_status'" == "ok" {
            local a = `ml_a'
            local b = `ml_b'
            local converged 1
            if ("`type'" == "ebbeta" & `a' + `b' >= 999999) | ///
                ("`type'" == "ebgamma" & `a' >= 1e6) {
                local ml_status "upper"
                local converged 0
            }
            else if "`type'" == "ebbeta" & `a' + `b' < 1e-3 {
                local ml_status "lower"
                local converged 0
            }
        }
        if "`ml_status'" == "upper" {
            display as text "note: maximum likelihood finds no between-unit " ///
                "variance (the prior size goes to infinity); the prior is set " ///
                "at the floor around the pooled rate, so rates shrink almost fully to it"
            if "`type'" == "ebbeta" {
                local a = 999999*`ml_pooled'
                local b = 999999*(1 - `ml_pooled')
            }
            else {
                local a = 1e6
                local b = 1e6/`ml_pooled'
            }
            local floor 1
        }
        else if "`ml_status'" == "lower" {
            display as text "note: maximum likelihood puts the prior size at 0 " ///
                "(rates near 0 and 1 only); falling back to a uniform prior (alpha=1, beta=1)"
            local a = 1
            local b = 1
            local fallback 1
        }
        else if "`ml_status'" != "ok" {
            display as error "maximum likelihood for the prior did not converge; " ///
                "use method(mm), or supply the prior with prior(# #)"
            exit 430
        }
        mata: _rs_llat("`success'", "`denominator'", "`touse'", `t', `a', `b')
    }

    if "`method'" != "prior" & `N' < 20 {
        display as text "note: `N' units; with fewer than about 20 units the " ///
            "estimated prior is imprecise and posterior intervals can cover " ///
            "less than their nominal level"
    }

    * ---- shrink -----------------------------------------------------------
    if "`type'" == "ebbeta" {
        local priormean = `a'/(`a' + `b')
        local priorn    = `a' + `b'
        local priorsd   = sqrt(`a'*`b'/((`a' + `b')^2*(`a' + `b' + 1)))

        quietly generate double `generate' = ///
            (`success' + `a')/(`denominator' + `a' + `b') if `touse'
        label variable `generate' "EB Beta-binomial shrunken rate"
        if `haveci' {
            * Posterior is Beta(y + a, n - y + b); quantiles via invibeta()
            quietly generate double `generate'_lb = ///
                invibeta(`success' + `a', `denominator' - `success' + `b', `plo') if `touse'
            quietly generate double `generate'_ub = ///
                invibeta(`success' + `a', `denominator' - `success' + `b', `phi') if `touse'
            label variable `generate'_lb "EB posterior `ci'% lower bound"
            label variable `generate'_ub "EB posterior `ci'% upper bound"
        }
        if "`rel'" != "" {
            * Beta-binomial reliability = shrinkage weight on the unit's
            * own data = n/(n + alpha + beta); see Field, Malone, Dong, Booth, and Hastings (2026).
            quietly generate double `rel' = ///
                `denominator'/(`denominator' + `a' + `b') if `touse'
            label variable `rel' "Beta-binomial reliability n/(n + alpha + beta)"
        }
        if "`adams'" != "" {
            * Adams (2009) signal-to-noise: between-unit variance of the
            * prior over itself plus the binomial variance at the unit's
            * OWN observed rate.  Kept as Adams defines it, for comparison:
            * a unit with a raw rate of 0 or 1 gets 1.0 at any caseload,
            * the incoherence Field, Malone, Dong, Booth, and Hastings (2026) document.
            local vtrue = `a'*`b'/((`a' + `b')^2*(`a' + `b' + 1))
            quietly generate double `adams' = `vtrue'/(`vtrue' + ///
                `praw'*(1 - `praw')/`denominator') if `touse'
            label variable `adams' "Adams (2009) signal-to-noise reliability"
        }
        if "`pbelow'" != "" {
            * Posterior Beta(y + a, n - y + b): P(true rate < threshold)
            quietly generate double `pbelow' = ibeta(`success' + `a', ///
                `denominator' - `success' + `b', `threshold') if `touse'
            label variable `pbelow' "EB posterior P(true rate < `threshold')"
        }
        if `"`minrel'"' != "" {
            * reliability n/(n + M) reaches minrel when n >= M*minrel/(1 - minrel)
            local minn = ceil(`priorn'*`minrel'/(1 - `minrel') - 1e-9)
        }
        if "`method'" == "mm" local how ""
        else if "`method'" == "ml" local how " fit by maximum likelihood"
        else local how " from prior()"
        local priordesc "Beta(alpha, beta)`how'; prior sample size = alpha + beta"
    }
    else {
        * mean of Gamma(a, rate b) is a/b; under method(mm) a/b is the
        * grand rate rbar, kept exactly as computed
        if "`method'" == "mm" local priormean = `rbar'
        else local priormean = `a'/`b'
        local priorn  = `b'
        local priorsd = sqrt(`a')/`b'

        quietly generate double `generate' = ///
            (`success' + `a')/(`denominator' + `b') if `touse'
        label variable `generate' "EB Poisson-gamma shrunken rate"
        if `haveci' {
            * Posterior is Gamma(y + a, rate E + b); quantiles via invgammap()
            quietly generate double `generate'_lb = ///
                invgammap(`success' + `a', `plo')/(`denominator' + `b') if `touse'
            quietly generate double `generate'_ub = ///
                invgammap(`success' + `a', `phi')/(`denominator' + `b') if `touse'
            label variable `generate'_lb "EB posterior `ci'% lower bound"
            label variable `generate'_ub "EB posterior `ci'% upper bound"
        }
        if "`method'" == "mm" local how ""
        else if "`method'" == "ml" local how " fit by maximum likelihood"
        else local how " from prior()"
        local priordesc "Gamma(alpha, rate beta)`how'; prior exposure = beta"
    }

    * ---- who moved the most --------------------------------------------
    tempvar amove
    tempname mm
    quietly generate double `amove' = abs(`generate' - `praw') if `touse'
    quietly summarize `amove' if `touse', meanonly
    scalar `mm' = r(max)
    tempvar obsn
    quietly generate long `obsn' = _n
    quietly summarize `obsn' if `touse' & `amove' >= `mm', meanonly
    local mobs = r(min)
    if "`id'" != "" {
        capture confirm string variable `id'
        if !_rc local unitlab = `id'[`mobs']
        * whole-number ids print in full, so a 10-digit NPI prints as typed
        else if `id'[`mobs'] == int(`id'[`mobs']) ///
                local unitlab = strtrim(strofreal(`id'[`mobs'], "%20.0f"))
        else    local unitlab = strofreal(`id'[`mobs'])
        local unitlab `"`id' = `unitlab'"'
    }
    else local unitlab "observation `mobs'"
    local rawmost   = `praw'[`mobs']
    local shrunkmost = `generate'[`mobs']

    * ---- output ----------------------------------------------------------
    display as text "Empirical-Bayes shrinkage (" as result "`type'" ///
        as text "), " as result `N' as text cond(`N' == 1, " unit", " units")
    display as text "  prior: `priordesc'"
    display as text "  alpha = " as result %9.4f `a' ///
        as text "   beta = " as result %9.4f `b' ///
        as text "   prior mean = " as result %7.4f `priormean' ///
        as text "   prior size = " as result %9.2f `priorn'
    if "`method'" == "ml" display as text "  log likelihood = " as result %12.4f `ml_ll'
    display as text "  shrunken rates in " as result "`generate'" ///
        _c
    if `haveci' display as text "; `ci'% posterior interval in " ///
        as result "`generate'_lb" as text ", " as result "`generate'_ub" _c
    display ""
    if "`rel'" != "" {
        tempname meanrel
        quietly summarize `rel' if `touse', meanonly
        scalar `meanrel' = r(mean)
        display as text "  Beta-binomial reliability in " as result "`rel'" ///
            as text " (mean = " as result %7.4f `meanrel' as text ")"
    }
    if "`adams'" != "" {
        tempname meanadams
        quietly summarize `adams' if `touse', meanonly
        scalar `meanadams' = r(mean)
        display as text "  Adams (2009) reliability in " as result "`adams'" ///
            as text " (mean = " as result %7.4f `meanadams' as text ")"
    }
    if "`pbelow'" != "" {
        display as text "  posterior P(true rate < " as result "`threshold'" ///
            as text ") in " as result "`pbelow'"
    }
    if `"`minrel'"' != "" {
        display as text "  caseload for reliability >= " as result "`minrel'" ///
            as text ": n >= " as result `minn'
    }
    display as text "  largest move: " as result `"`unitlab'"' ///
        as text ", raw " as result %7.4f `rawmost' ///
        as text " -> shrunken " as result %7.4f `shrunkmost' ///
        as text " (max |raw - shrunken| = " as result %7.4f `mm' as text ")"

    * ---- stored results --------------------------------------------------
    return scalar N       = `N'
    return scalar alpha   = `a'
    return scalar beta    = `b'
    return scalar mean    = `priormean'
    return scalar M       = `priorn'
    return scalar sd      = `priorsd'
    return scalar maxmove = `mm'
    return scalar floor   = `floor'
    return scalar fallback = `fallback'
    if "`method'" == "ml" {
        return scalar ll        = `ml_ll'
        return scalar converged = `converged'
    }
    if "`rel'" != "" return scalar meanrel = `meanrel'
    if "`adams'" != "" return scalar meanadams = `meanadams'
    if `"`threshold'"' != "" return scalar threshold = `threshold'
    if `"`minrel'"' != "" {
        return scalar minrel = `minrel'
        return scalar minn   = `minn'
    }
    return local  type      "`type'"
    return local  method    "`method'"
    return local  maxunit   `"`unitlab'"'
    return local  generate  "`generate'"
end

version 16.0
mata:
mata set matastrict on

// Log likelihood of the beta-binomial (type 1) or of the negative binomial
// (type 2: Poisson-gamma marginal, exposure n) at the prior (a, b), with its
// first and second derivatives in a and b; constants are included so the
// value is the full log likelihood.  Returns (v, da, db, haa, hab, hbb).
real rowvector _rs_raw(real scalar type, real scalar a, real scalar b,
    real colvector y, real colvector n)
{
    real scalar N, v, da, db, haa, hab, hbb

    N = rows(y)
    if (type == 1) {
        v = sum(lngamma(y :+ a) + lngamma(n - y :+ b) - lngamma(n :+ (a + b))) +
            N*(lngamma(a + b) - lngamma(a) - lngamma(b)) +
            sum(lngamma(n :+ 1) - lngamma(y :+ 1) - lngamma(n - y :+ 1))
        da = sum(digamma(y :+ a) - digamma(n :+ (a + b))) +
            N*(digamma(a + b) - digamma(a))
        db = sum(digamma(n - y :+ b) - digamma(n :+ (a + b))) +
            N*(digamma(a + b) - digamma(b))
        haa = sum(trigamma(y :+ a) - trigamma(n :+ (a + b))) +
            N*(trigamma(a + b) - trigamma(a))
        hab = N*trigamma(a + b) - sum(trigamma(n :+ (a + b)))
        hbb = sum(trigamma(n - y :+ b) - trigamma(n :+ (a + b))) +
            N*(trigamma(a + b) - trigamma(b))
    }
    else {
        v = sum(lngamma(y :+ a) - lngamma(y :+ 1) + y :* ln(n) -
            (y :+ a) :* ln(n :+ b)) + N*(a*ln(b) - lngamma(a))
        da = sum(digamma(y :+ a) - ln(n :+ b)) + N*(ln(b) - digamma(a))
        db = N*a/b - sum((y :+ a) :/ (n :+ b))
        haa = sum(trigamma(y :+ a)) - N*trigamma(a)
        hab = N/b - sum(1 :/ (n :+ b))
        hbb = sum((y :+ a) :/ (n :+ b):^2) - N*a/b^2
    }
    return((v, da, db, haa, hab, hbb))
}

// The log likelihood with its gradient and Hessian in p = (ln a, ln b)
void _rs_lnder(real scalar type, real rowvector p, real colvector y,
    real colvector n, real scalar v, real rowvector g, real matrix H)
{
    real scalar a, b
    real rowvector r

    a = exp(p[1])
    b = exp(p[2])
    r = _rs_raw(type, a, b, y, n)
    v = r[1]
    g = (a*r[2], b*r[3])
    H = (a*r[2] + a^2*r[4], a*b*r[5] \ a*b*r[5], b*r[3] + b^2*r[6])
}

// Profile step: for a fixed prior size s = ln(a + b) (type 1) or
// s = ln(a) (type 2), maximize the log likelihood over the prior mean,
// coded as u = logit(a/(a + b)) or u = ln(b/a).  The log likelihood is
// concave in the mean, so its score falls as u rises: Newton steps from u0,
// with bisection once the root is bracketed.  Returns (v, a, b, u), or
// missing values if the likelihood cannot be evaluated.
real rowvector _rs_inner(real scalar type, real scalar s, real scalar u0,
    real colvector y, real colvector n)
{
    real scalar S, u, unew, lo, hi, a, b, m, f, fp, j
    real rowvector r

    S = exp(s)
    u = u0
    lo = .
    hi = .
    for (j = 1; j <= 200; j++) {
        if (type == 1) {
            m = invlogit(u)
            a = S*m
            b = S*(1 - m)
        }
        else {
            a = S
            b = S*exp(u)
        }
        r = _rs_raw(type, a, b, y, n)
        if (type == 1) {
            f = r[2] - r[3]
            fp = S*m*(1 - m)*(r[4] - 2*r[5] + r[6])
        }
        else {
            f = b*r[3]
            fp = b*r[3] + b^2*r[6]
        }
        if (hasmissing(r) | hasmissing(fp)) return(J(1, 4, .))
        if (f == 0) break
        if (f > 0) lo = u
        else       hi = u
        unew = u - f/fp
        if (hasmissing(unew) | fp >= 0 | (lo < . & unew <= lo) |
            (hi < . & unew >= hi)) {
            if (lo < . & hi < .) unew = (lo + hi)/2
            else if (lo < .)     unew = u + 2
            else                 unew = u - 2
        }
        if (abs(unew - u) <= 1e-14*(1 + abs(u))) break
        u = unew
    }
    if (type == 1) {
        m = invlogit(u)
        a = S*m
        b = S*(1 - m)
    }
    else {
        a = S
        b = S*exp(u)
    }
    r = _rs_raw(type, a, b, y, n)
    if (hasmissing(r[1])) return(J(1, 4, .))
    return((r[1], a, b, u))
}

// Rounding scale of the log likelihood at (a, b): the sum of the absolute
// values of its terms, which cancel to a much smaller total when the
// denominators are large
real scalar _rs_mag(real scalar type, real scalar a, real scalar b,
    real colvector y, real colvector n)
{
    if (type == 1) {
        return(sum(abs(lngamma(n :+ (a + b))) + lngamma(n :+ 1) +
            abs(lngamma(y :+ a)) + abs(lngamma(n - y :+ b))) +
            rows(y)*abs(lngamma(a + b)))
    }
    return(sum(abs(lngamma(y :+ a)) + abs((y :+ a) :* ln(n :+ b)) +
        abs(y :* ln(n))) + rows(y)*(abs(a*ln(b)) + abs(lngamma(a))))
}

// TRUE when profile point r1 has a higher log likelihood than r2, with an
// unusable (missing) point ranked lowest
real scalar _rs_better(real rowvector r1, real rowvector r2)
{
    if (hasmissing(r1[1])) return(0)
    if (hasmissing(r2[1])) return(1)
    return(r1[1] > r2[1])
}

// Fit the prior by maximum likelihood.  Sets the locals ml_status (ok,
// upper, lower, or fail), ml_a, ml_b, ml_pooled (pooled rate), and
// ml_score (score for between-unit variance at the boundary).
void _rs_ml(string scalar yn, string scalar nn, string scalar tn,
    real scalar type)
{
    real colvector y, n
    real scalar phat, score, scale, K, k, kbest, slo, shi, lo, hi, x1, x2,
        gr, j, u, v, tol
    real rowvector sgrid, r1, r2, rbest, p, g
    real matrix prof, H

    y = st_data(., yn, tn)
    n = st_data(., nn, tn)
    phat = sum(y)/sum(n)
    if (type == 1) {
        score = sum((y - n*phat):^2 - n*phat*(1 - phat))
        scale = sum(n*phat*(1 - phat))
    }
    else {
        score = sum((y - n*phat):^2 - y)
        scale = sum(y)
    }
    st_local("ml_pooled", strofreal(phat, "%21.0g"))
    st_local("ml_score", strofreal(score, "%21.0g"))
    // no excess spread at the boundary: the maximum is at no between-unit
    // variance (the relative margin absorbs rounding, as in Bernoulli data)
    if (score <= 1e-9*scale) {
        st_local("ml_status", "upper")
        return
    }
    // profile log likelihood on a grid of prior sizes from 0.001 to the
    // floor size (999,999 for ebbeta, alpha = 1e6 for ebgamma)
    K = 43
    slo = ln(1e-3)
    shi = (type == 1 ? ln(999999) : ln(1e6))
    sgrid = slo :+ (shi - slo)*(0..(K - 1))/(K - 1)
    prof = J(K, 4, .)
    u = (type == 1 ? logit(phat) : -ln(phat))
    for (k = 1; k <= K; k++) {
        prof[k, .] = _rs_inner(type, sgrid[k], u, y, n)
        if (!hasmissing(prof[k, 4])) u = prof[k, 4]
    }
    kbest = 1
    for (k = 2; k <= K; k++) {
        if (_rs_better(prof[k, .], prof[kbest, .])) kbest = k
    }
    if (hasmissing(prof[kbest, 1])) {
        st_local("ml_status", "fail")
        return
    }
    // golden-section search between the neighbors of the best grid point
    lo = sgrid[max((kbest - 1, 1))]
    hi = sgrid[min((kbest + 1, K))]
    u = prof[kbest, 4]
    gr = (sqrt(5) - 1)/2
    x1 = hi - gr*(hi - lo)
    x2 = lo + gr*(hi - lo)
    r1 = _rs_inner(type, x1, u, y, n)
    r2 = _rs_inner(type, x2, u, y, n)
    for (j = 1; j <= 100; j++) {
        if (hi - lo <= 1e-10) break
        if (_rs_better(r1, r2)) {
            hi = x2
            x2 = x1
            r2 = r1
            x1 = hi - gr*(hi - lo)
            r1 = _rs_inner(type, x1, (hasmissing(r2[4]) ? u : r2[4]), y, n)
        }
        else {
            lo = x1
            x1 = x2
            r1 = r2
            x2 = lo + gr*(hi - lo)
            r2 = _rs_inner(type, x2, (hasmissing(r1[4]) ? u : r1[4]), y, n)
        }
    }
    rbest = prof[kbest, .]
    if (_rs_better(r1, rbest)) rbest = r1
    if (_rs_better(r2, rbest)) rbest = r2
    // a maximum at the ends of the size range is a boundary solution; tol
    // allows for rounding in the log likelihood
    tol = 1e-9*(1 + abs(rbest[1])) +
        1e-14*_rs_mag(type, rbest[2], rbest[3], y, n)
    if (!hasmissing(prof[K, 1]) & prof[K, 1] >= rbest[1] - tol) {
        st_local("ml_status", "upper")
        return
    }
    if (type == 1 & !hasmissing(prof[1, 1]) & prof[1, 1] >= rbest[1] - tol) {
        st_local("ml_status", "lower")
        return
    }
    // finish with Newton steps on the full score, then accept a point where
    // the Hessian is negative definite and the Newton decrement
    // -g*inv(H)*g' is negligible
    p = _rs_polish(type, (ln(rbest[2]), ln(rbest[3])), y, n, tol)
    _rs_lnder(type, p, y, n, v, g, H)
    if (hasmissing(v) | hasmissing(g) | hasmissing(H)) {
        st_local("ml_status", "fail")
        return
    }
    if (all(symeigenvalues((H + H')/2) :< 0) & -g*luinv(H)*g' < 1e-7 &
        v >= rbest[1] - tol) {
        st_local("ml_status", "ok")
        st_local("ml_a", strofreal(exp(p[1]), "%21.0g"))
        st_local("ml_b", strofreal(exp(p[2]), "%21.0g"))
        return
    }
    st_local("ml_status", "fail")
}

// Newton steps on the score in (ln a, ln b), taken only while the Hessian
// is negative definite; each step is halved until it shrinks the largest
// gradient element without lowering the log likelihood beyond rounding,
// up to 50 steps (tol is the rounding allowance).  Along a flat ridge of the likelihood the change in the
// log likelihood is too small to steer by, while the score stays accurate.
real rowvector _rs_polish(real scalar type, real rowvector p0,
    real colvector y, real colvector n, real scalar tol)
{
    real scalar j, h, t, v0, v, vnew, moved
    real rowvector p, pnew, g, gnew, step
    real matrix H, Hnew

    p = p0
    _rs_lnder(type, p, y, n, v, g, H)
    if (hasmissing(v) | hasmissing(g) | hasmissing(H)) return(p0)
    v0 = v
    for (j = 1; j <= 50; j++) {
        if (max(abs(g)) == 0) break
        if (!all(symeigenvalues((H + H')/2) :< 0)) break
        step = -g*luinv(H)
        if (hasmissing(step)) break
        moved = 0
        t = 1
        for (h = 1; h <= 20; h++) {
            pnew = p + t*step
            _rs_lnder(type, pnew, y, n, vnew, gnew, Hnew)
            if (!hasmissing(vnew) & !hasmissing(gnew) & !hasmissing(Hnew)) {
                if (max(abs(gnew)) < max(abs(g)) & vnew >= v0 - tol) {
                    moved = 1
                    break
                }
            }
            t = t/2
        }
        if (!moved) break
        p = pnew
        v = vnew
        g = gnew
        H = Hnew
    }
    return(p)
}

// log likelihood at a given prior, into the local ml_ll
void _rs_llat(string scalar yn, string scalar nn, string scalar tn,
    real scalar type, real scalar a, real scalar b)
{
    real colvector y, n
    real rowvector r

    y = st_data(., yn, tn)
    n = st_data(., nn, tn)
    r = _rs_raw(type, a, b, y, n)
    st_local("ml_ll", strofreal(r[1], "%21.0g"))
}
end
