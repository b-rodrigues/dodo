# Manual entry: [LASSO] lassoinfo — Display information about lasso estimation results
# URL: https://www.stata.com/manuals/lassolassoinfo.pdf

test_that("lassoinfo: Examples 1-4 (lasso, dsregress cv/plugin, poivregress, xporegress summary & each)", {
  # Examples 1-2 on fakesurvey_vl
  code1 <- '
use fakesurvey_vl.dta, clear
vl rebuild
lasso linear q104 $idemographics $ifactors $vlcontinuous, rseed(1234)
lassoinfo
display "LI1_NAMES=" r(names)
matrix T1 = r(table)
display "LI1_ROWS=" rowsof(T1)

vl modify factors = factors - (q41)
vl move (q22) vlother
vl rebuild
dsregress q104 i.q41 q22, controls(($idemographics) $ifactors $vlcontinuous) selection(cv) rseed(1234)
lassoinfo
matrix T2C = r(table)
display "LI2C_ROWS=" rowsof(T2C)

dsregress q104 i.q41 q22, controls(($idemographics) $ifactors $vlcontinuous)
display "LI2P_N=" e(N)
display "LI2P_P=" e(k_controls)
display "LI2P_KSEL=" e(k_controls_sel)
display "LI2P_B41=" %12.7f _b[1.q41]
display "LI2P_B22=" %12.7f _b[q22]
lassoinfo
matrix T2P = r(table)
display "LI2P_L1=" %12.7f T2P[1,1]
display "LI2P_K1=" T2P[1,2]
display "LI2P_K2=" T2P[2,2]
display "LI2P_K3=" T2P[3,2]
'
  res1 <- run_manual_example(code1, data = "fakesurvey_vl")
  expect_equal(res1$status, 0L, info = res1$output)

  expect_equal(manual_num(res1, "LI1_ROWS"), 1)
  expect_equal(manual_num(res1, "LI2C_ROWS"), 3)
  expect_manual_output_match(res1, "1bn\\.q41")

  # Exact Stata 19 plugin values from lassoinfo.pdf p. 5!
  expect_equal(manual_num(res1, "LI2P_N"), 914)
  expect_equal(manual_num(res1, "LI2P_P"), 274)
  expect_equal(manual_num(res1, "LI2P_KSEL"), 33)
  expect_manual_num_approx(res1, "LI2P_B41", 0.8410538, tol = 1e-4)
  expect_manual_num_approx(res1, "LI2P_B22", -0.0878443, tol = 1e-4)
  expect_manual_num_approx(res1, "LI2P_L1", 0.1467287, tol = 1e-5)
  expect_equal(manual_num(res1, "LI2P_K1"), 18)
  expect_equal(manual_num(res1, "LI2P_K2"), 16)
  expect_equal(manual_num(res1, "LI2P_K3"), 15)

  # Examples 3-4: poivregress (mroz2) and xporegress (breathe) with and without each
  code2 <- '
use mroz2.dta, clear
vl create vars = (kidslt6 kidsge6 age husage city exper)
vl substitute vars2 = c.vars c.vars#c.vars
vl create iv = (huseduc motheduc fatheduc)
vl substitute iv2 = c.iv c.iv#c.iv
poivregress lwage (educ = $iv2), controls($vars2) selection(cv) rseed(12345)
estimates store poivregresscv
lassoinfo poivregresscv
matrix T3 = r(table)
display "LI3_ROWS=" rowsof(T3)

use breathe.dta, clear
vl set
vl move (siblings_old siblings_young) vlcontinuous
vl create mycontinuous = vlcontinuous - (react no2_class)
vl substitute mycontrols = i.vlcategorical mycontinuous
xporegress react no2_class, controls($mycontrols) xfolds(3) resample(2) selection(cv) rseed(12345)
lassoinfo
matrix T4S = r(table)
display "LI4S_ROWS=" rowsof(T4S)
lassoinfo, each
matrix T4E = r(table)
display "LI4E_ROWS=" rowsof(T4E)
'
  res2 <- run_manual_example(code2, data = c("mroz2", "breathe"))
  expect_equal(res2$status, 0L, info = res2$output)

  expect_equal(manual_num(res2, "LI3_ROWS"), 3)
  expect_manual_output_match(res2, "pred\\(educ\\)")
  expect_equal(manual_num(res2, "LI4S_ROWS"), 2)
  expect_equal(manual_num(res2, "LI4E_ROWS"), 12)
})
