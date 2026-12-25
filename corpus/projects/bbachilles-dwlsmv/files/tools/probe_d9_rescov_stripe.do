*! probe_d9_rescov_stripe.do -- the e(b) stripe sem writes for cov(e.y1*e.y2) (spec D6, D9)
*!
*! Diagnostic, not a test. Spec Module 11 D9 left "the stripe sem writes for
*! cov(e.y1*e.y2)" unestablished; D6's residual-covariance name /cov(e.yc,e.yr)
*! was inferred from sem's factor-covariance naming. This prints, for each model,
*! e(b)'s full column names, e(Cns), e(oyvars) and e(N_groups), so the order
*! of the two indicators in the name, the effect of @v and @0, and the grouped
*! stripe can be read. Output: tools/probe_d9_rescov_stripe_stata<v>.txt (the
*! ==== and D9 lines of the log). StataMP 18 run 2026-11-24; StataMP 16.1 run 2026-11-28, output byte-identical (253 lines).
*!
*! Run: StataMP-64 /e do tools/probe_d9_rescov_stripe.do (from the repo root).

version 16
clear all
set seed 20261124
set obs 200
generate double f = rnormal()
foreach v in y1 y2 y3 y4 y5 y6 {
    generate double `v' = 0.7*f + rnormal()
}
generate byte grp = mod(_n, 2) + 1

capture program drop d9
program define d9
    args paths opts
    display "==== `paths' , `opts'"
    capture noisily sem `paths', `opts' noestimate
    if _rc {
        display "D9RC " _rc
        exit
    }
    local n : colfullnames e(b)
    foreach w of local n {
        display "D9N `w'"
    }
    display "D9OY `e(oyvars)'"
    display "D9G " e(N_groups)
    capture noisily matrix list e(Cns)
end

* 1 declared order, the pair written in order
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2)"
* 2 the pair written in reverse order
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y2*e.y1)"
* 3 indicators declared out of alphabetical order
d9 "(F1 -> y3 y1 y4 y2)" "cov(e.y1*e.y3)"
* 4 the same, the pair reversed
d9 "(F1 -> y3 y1 y4 y2)" "cov(e.y3*e.y1)"
* 5 two factors, a cross-factor pair, endogenous F2
d9 "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)" "cov(e.y1*e.y4)"
* 6 fixed at a nonzero value
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2@0.3)"
* 7 fixed at zero
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2@0)"
* 8 an equality constraint through two residual covariances
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2@c e.y3*e.y4@c)"
* 9 two pairs, varlist shorthand
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2 e.y3*e.y4)"
* 10 two groups
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2) group(grp) ginvariant(none)"
* 11 two groups, sem's default invariance
d9 "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2) group(grp)"
* 12 a residual covariance with a factor's disturbance (sem refuses or not)
d9 "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)" "cov(e.y1*e.F2)"
