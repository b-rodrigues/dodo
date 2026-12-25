* CERTIFICATION FILE for xtetsu 1.0.2
* (reference values computed with panelauto() of rpanelauto 1.1.0 and
*  forecast::ets() of forecast 9.0.2; relative tolerance 1e-4)
version 16.0
clear all
set more off

* grunfeld: ets() in companies 1 to 3 (ETS(M,N,N), ETS(A,N,N), ETS(A,N,N))
webuse grunfeld, clear
quietly xtetsu invest if company <= 3, forecast(2) heterogeneity
matrix M = r(models)
matrix F = r(forecasts)
matrix H = r(heterogeneity)
assert rowsof(M) == 3 & rowsof(F) == 6
assert rownumb(H, "error_type") == 1
assert el(M, 1, colnumb(M, "error")) == 2
assert el(M, 1, colnumb(M, "trend")) == 0
assert el(M, 1, colnumb(M, "damped")) == 0
assert el(M, 1, colnumb(M, "season")) == 0
assert reldif(el(M, 1, colnumb(M, "llf")), -123.565874) < 1e-4
assert reldif(el(M, 1, colnumb(M, "aicc")), 254.631747) < 1e-4
assert el(M, 2, colnumb(M, "error")) == 1
assert el(M, 2, colnumb(M, "trend")) == 0
assert el(M, 2, colnumb(M, "damped")) == 0
assert el(M, 2, colnumb(M, "season")) == 0
assert reldif(el(M, 2, colnumb(M, "llf")), -123.334890) < 1e-4
assert reldif(el(M, 2, colnumb(M, "aicc")), 254.169780) < 1e-4
assert el(M, 3, colnumb(M, "error")) == 1
assert el(M, 3, colnumb(M, "trend")) == 0
assert el(M, 3, colnumb(M, "damped")) == 0
assert el(M, 3, colnumb(M, "season")) == 0
assert reldif(el(M, 3, colnumb(M, "llf")), -97.350002) < 1e-4
assert reldif(el(M, 3, colnumb(M, "aicc")), 202.200004) < 1e-4
assert reldif(F[1,4], 1486.681740) < 1e-4
assert reldif(F[1,5], 836.904170) < 1e-4
assert reldif(F[1,6], 2136.459309) < 1e-4
assert reldif(F[2,4], 1486.681740) < 1e-4
assert reldif(F[2,5], 556.451372) < 1e-4
assert reldif(F[2,6], 2416.912107) < 1e-4
assert reldif(F[3,4], 535.824190) < 1e-4
assert reldif(F[3,5], 315.635532) < 1e-4
assert reldif(F[3,6], 756.012849) < 1e-4
assert reldif(F[4,4], 535.824190) < 1e-4
assert reldif(F[4,5], 297.583940) < 1e-4
assert reldif(F[4,6], 774.064441) < 1e-4
assert reldif(F[5,4], 189.599000) < 1e-4
assert reldif(F[5,5], 129.545231) < 1e-4
assert reldif(F[5,6], 249.652769) < 1e-4
assert reldif(F[6,4], 189.599000) < 1e-4
assert reldif(F[6,5], 104.674392) < 1e-4
assert reldif(F[6,6], 274.523608) < 1e-4

* grunfeld_reverse: backcasts (reverse = TRUE in R)
quietly xtetsu invest if company <= 3, reverse forecast(2)
matrix F = r(forecasts)
assert missing(F[1,3])
assert reldif(F[1,4], 322.420088) < 1e-4
assert reldif(F[1,5], 187.104950) < 1e-4
assert reldif(F[1,6], 457.735226) < 1e-4
assert reldif(F[2,4], 322.420088) < 1e-4
assert reldif(F[2,5], 135.146521) < 1e-4
assert reldif(F[2,6], 509.693655) < 1e-4
assert reldif(F[3,4], 209.914544) < 1e-4
assert reldif(F[3,5], -10.096285) < 1e-4
assert reldif(F[3,6], 429.925373) < 1e-4
assert reldif(F[4,4], 209.914544) < 1e-4
assert reldif(F[4,5], -101.212185) < 1e-4
assert reldif(F[4,6], 521.041272) < 1e-4
assert reldif(F[5,4], 33.101189) < 1e-4
assert reldif(F[5,5], -26.952727) < 1e-4
assert reldif(F[5,6], 93.155106) < 1e-4
assert reldif(F[6,4], 33.101189) < 1e-4
assert reldif(F[6,5], -51.823624) < 1e-4
assert reldif(F[6,6], 118.026003) < 1e-4

di as res _n "xtetsu: all certification checks passed"
