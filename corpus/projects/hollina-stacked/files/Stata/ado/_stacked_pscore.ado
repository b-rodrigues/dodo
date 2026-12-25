*! version 0.1.0  02jul2026
*! stacked pscore: propensity-score-adjusted Q-weights (Appendix A4)
*! Adds a new weight column to the stacked dataset in memory. Users should
*! estimate and trim propensity scores before calling (values must be
*! strictly inside (0, 1)).
program define _stacked_pscore, rclass
    version 16

    syntax , PScore(varname numeric) [ WEIGHTvar(varname numeric) ///
        DATAtype(string) GENerate(name) REPLACE ]

    if "`generate'" == "" local generate "q_weight_ps"
    if "`datatype'" == "" local datatype "panel"
    if "`datatype'" == "rcs" local datatype "repeated_cross_section"
    if !inlist("`datatype'", "panel", "repeated_cross_section") {
        display as error "datatype() must be panel or repeated_cross_section (rcs)"
        exit 198
    }

    foreach v in sub_exp event_time treat {
        capture confirm variable `v', exact
        if _rc {
            display as error "variable `v' not found; this command requires output from stacked build"
            exit 111
        }
    }

    capture confirm variable `generate', exact
    if _rc == 0 {
        if "`replace'" == "" {
            display as error "variable `generate' already exists; use generate() for a different name or specify replace"
            exit 110
        }
        drop `generate'
    }

    * ---- propensity-score validation -------------------------------------------
    quietly count if missing(`pscore')
    if r(N) > 0 {
        display as error "propensity score `pscore' contains " r(N) " missing value(s)"
        exit 416
    }
    quietly count if `pscore' <= 0 | `pscore' >= 1
    if r(N) > 0 {
        display as error "propensity scores must be strictly between 0 and 1; found " r(N) " value(s) at or beyond the boundaries"
        display as error "trim extreme values first, e.g.: keep if `pscore' > 0.01 & `pscore' < 0.99"
        exit 459
    }

    * overlap: every sub_exp x event_time cell needs at least one control
    tempvar ncell
    quietly egen double `ncell' = total(1 - treat), by(sub_exp event_time)
    quietly count if `ncell' == 0
    if r(N) > 0 {
        display as error "no control units in one or more sub_exp x event_time cells;"
        display as error "propensity score weighting requires controls in every cell"
        exit 459
    }
    drop `ncell'

    * ---- IPW-for-ATT and effective weight ---------------------------------------
    tempvar ipw cw
    quietly gen double `ipw' = cond(treat == 1, 1, `pscore' / (1 - `pscore'))
    if "`weightvar'" != "" quietly gen double `cw' = `weightvar' * `ipw'
    else                   quietly gen double `cw' = `ipw'

    if "`datatype'" == "panel" {
        tempvar st_t st_c sb_t sb_c
        quietly egen double `st_t' = total(treat * `cw')
        quietly egen double `st_c' = total((1 - treat) * `cw')
        quietly egen double `sb_t' = total(treat * `cw'), by(sub_exp)
        quietly egen double `sb_c' = total((1 - treat) * `cw'), by(sub_exp)

        quietly gen double `generate' = `cw'
        quietly replace `generate' = `cw' * (`sb_t' / `st_t') / (`sb_c' / `st_c') ///
            if treat == 0
    }
    else {
        tempvar st_t sb_t ste_t ste_c sbe_t sbe_c
        quietly egen double `st_t'  = total(treat * `cw')
        quietly egen double `sb_t'  = total(treat * `cw'), by(sub_exp)
        quietly egen double `ste_t' = total(treat * `cw'), by(event_time)
        quietly egen double `ste_c' = total((1 - treat) * `cw'), by(event_time)
        quietly egen double `sbe_t' = total(treat * `cw'), by(sub_exp event_time)
        quietly egen double `sbe_c' = total((1 - treat) * `cw'), by(sub_exp event_time)

        quietly gen double `generate' = ///
            (`sb_t' / `st_t') / (`sbe_t' / `ste_t') if treat == 1
        quietly replace `generate' = ///
            (`sb_t' / `st_t') / (`sbe_c' / `ste_c') if treat == 0
        quietly replace `generate' = `cw' * `generate'
    }

    label variable `generate' "Propensity-score-adjusted Q-weight"

    quietly summarize `generate'
    display as text ""
    display as text "created " as result "`generate'" ///
        as text " (mean " as result %9.6g r(mean) ///
        as text ", sum " as result %9.6g r(sum) as text ")"

    return scalar sum  = r(sum)
    return scalar mean = r(mean)
    return local  generate "`generate'"
end
