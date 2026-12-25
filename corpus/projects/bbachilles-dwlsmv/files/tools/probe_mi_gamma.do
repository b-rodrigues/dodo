*! Which factors sem treats as endogenous when an observed x predicts them (Module 12, modification indices: the surface rule)
*!
*! Executed under StataMP 18 on 2026-12-02 and StataMP 16.1 on 2026-12-03: rc 0, 498, 498, 0, 0, 498.
*! a1-a3: x predicts F2 only; cov(F1*e.F2) and cov(F1*F2) are refused, so F2 is endogenous.
*! a4-a5: x predicts F1-F3; cov(e.F1*e.F3) is accepted, and stays accepted when F3 <- F2 is added.
*! a6: (F2 <- x@0) still makes F2 endogenous to sem; dwlsmv drops an @0 path, and counts only active rows.
version 16
clear all
set seed 1
set obs 300
gen x = runiform()>.5
forvalues i=1/9 {
 gen y`i' = rnormal()
}
local m (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9)
local a1 sem `m' (F2 <- x), cov(x*F1@0 x*F3@0) noestimate
local a2 sem `m' (F2 <- x), cov(x*F1@0 x*F3@0 F1*e.F2) noestimate
local a3 sem `m' (F2 <- x), cov(x*F1@0 x*F3@0 F1*F2) noestimate
local a4 sem `m' (F1 F2 F3 <- x), cov(e.F1*e.F3) noestimate
local a5 sem `m' (F1 F2 F3 <- x) (F3 <- F2), cov(e.F1*e.F3) noestimate
local a6 sem `m' (F2 <- x@0), cov(x*F1@0 x*F3@0 F1*F2) noestimate
forvalues i=1/6 {
 capture noisily `a`i''
 di as res "PROBE a`i' rc=" _rc
}
