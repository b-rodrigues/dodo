*! version 1.0.0  13mar2026
*! contdid_export: Export contdid results to datasets
*!
*! UNOFFICIAL Stata translation of the R package contdid by
*! Callaway, Goodman-Bacon & Sant'Anna (2024).
*! "Difference-in-Differences with a Continuous Treatment"
*! arXiv: 2107.02637
*!
*! Author: Sebastian F. Johansson, BI Norwegian Business School
*! DISCLAIMER: This is an unofficial community implementation.
*! It is not affiliated with or endorsed by the original authors.
*! Use at your own risk.

cap program drop contdid_export
program define contdid_export
    syntax , PREfix(string) [REPlace]

    * -------------------------------------------------------
    * 1. ATT(d) dose-response curve
    * -------------------------------------------------------
    tempname M
    mat `M' = e(att_dose)

    preserve
    clear
    qui svmat `M', names(col)
    label var dose "Dose"
    label var att "ATT(d)"
    label var se "SE"
    label var ci_lo "95% CI lower"
    label var ci_hi "95% CI upper"
    label var ub_lo "95% uniform band lower"
    label var ub_hi "95% uniform band upper"
    qui save "`prefix'_att_dose.dta", `replace'
    di as text "Saved: `prefix'_att_dose.dta  (`=_N' obs)"
    restore

    * -------------------------------------------------------
    * 2. ACRT(d) dose-response curve
    * -------------------------------------------------------
    mat `M' = e(acrt_dose)

    preserve
    clear
    qui svmat `M', names(col)
    label var dose "Dose"
    label var acrt "ACRT(d)"
    label var se "SE"
    label var ci_lo "95% CI lower"
    label var ci_hi "95% CI upper"
    label var ub_lo "95% uniform band lower"
    label var ub_hi "95% uniform band upper"
    qui save "`prefix'_acrt_dose.dta", `replace'
    di as text "Saved: `prefix'_acrt_dose.dta  (`=_N' obs)"
    restore

    * -------------------------------------------------------
    * 3. Event study (all periods including base = 0)
    * -------------------------------------------------------
    mat `M' = e(period_results)
    local baseperiod = e(baseperiod)

    preserve
    clear
    qui svmat `M', names(col)

    * Add base period row at zero
    local np1 = _N + 1
    qui set obs `np1'
    qui replace period = `baseperiod' in `np1'
    foreach v in att se_att ci_lo_att ci_hi_att acrt se_acrt ci_lo_acrt ci_hi_acrt {
        qui replace `v' = 0 in `np1'
    }
    sort period

    label var period "Period"
    label var att "Overall ATT"
    label var se_att "SE(ATT)"
    label var ci_lo_att "95% CI lower (ATT)"
    label var ci_hi_att "95% CI upper (ATT)"
    label var acrt "Overall ACRT"
    label var se_acrt "SE(ACRT)"
    label var ci_lo_acrt "95% CI lower (ACRT)"
    label var ci_hi_acrt "95% CI upper (ACRT)"

    * Flag pre/post
    gen byte post = (period > `baseperiod')
    label var post "Post-treatment"

    qui save "`prefix'_event_study.dta", `replace'
    di as text "Saved: `prefix'_event_study.dta  (`=_N' obs, base period `baseperiod' = 0)"
    restore

    * -------------------------------------------------------
    * Summary
    * -------------------------------------------------------
    di as text ""
    di as text "Overall ATT  = " as result %9.4f e(overall_att) ///
       as text " (SE = " as result %7.4f e(se_overall_att) as text ")"
    di as text "Overall ACRT = " as result %9.4f e(overall_acrt) ///
       as text " (SE = " as result %7.4f e(se_overall_acrt) as text ")"
    di as text ""
    di as text "Files saved:"
    di as text "  `prefix'_att_dose.dta      — ATT(d) curve for dose-response plot"
    di as text "  `prefix'_acrt_dose.dta     — ACRT(d) curve for dose-response plot"
    di as text "  `prefix'_event_study.dta   — Period-by-period ATT & ACRT for event study"
end
