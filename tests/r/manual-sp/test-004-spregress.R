# Manual entry: [SP] spregress — Spatial autoregressive models
# URL: https://www.stata.com/manuals/spspregress.pdf

test_that("spregress gs2sls dvarlag matches Stata 19 manual example", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
spregress hrate ln_population ln_pdensity gini, gs2sls dvarlag(W)
display "B_LNPOP=" %18.12f _b[ln_population]
display "B_LNDEN=" %18.12f _b[ln_pdensity]
display "B_GINI=" %18.12f _b[gini]
display "B_CONS=" %18.12f _b[_cons]
display "B_WY=" %18.12f _b[W:hrate]
display "SE_LNPOP=" %18.12f _se[ln_population]
display "SE_LNDEN=" %18.12f _se[ln_pdensity]
display "SE_GINI=" %18.12f _se[gini]
display "SE_CONS=" %18.12f _se[_cons]
display "SE_WY=" %18.12f _se[W:hrate]
display "R2P=" %10.4f e(r2_p)
display "CHI2=" %10.2f e(chi2)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Spatial autoregressive model")
  expect_manual_output_match(res, "GS2SLS estimates")
  expect_manual_output_match(res, "Number of obs = 1,412")
  expect_manual_output_match(res, "Wald chi2\\(4\\) = 328\\.40")
  expect_manual_output_match(res, "Pseudo R2\\s+=\\s+0\\.1754")

  expect_manual_num_approx(res, "B_LNPOP", 0.195714, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_LNDEN", 1.060728, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_GINI", 77.10293, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_CONS", -28.79865, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_WY", 0.2270154, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_LNPOP", 0.2654999, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_LNDEN", 0.2303736, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_GINI", 5.330446, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_CONS", 2.945944, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_WY", 0.0607158, rel_tol = 1e-5)
  expect_manual_num_approx(res, "R2P", 0.1754, tol = 1e-4)
  expect_manual_num_approx(res, "CHI2", 328.40, tol = 0.01)
})

test_that("spregress gs2sls dvarlag + errorlag matches Stata 19 manual example", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
spregress hrate ln_population ln_pdensity gini, gs2sls dvarlag(W) errorlag(W)
display "B_LNPOP=" %18.12f _b[ln_population]
display "B_LNDEN=" %18.12f _b[ln_pdensity]
display "B_GINI=" %18.12f _b[gini]
display "B_CONS=" %18.12f _b[_cons]
display "B_WY=" %18.12f _b[W:hrate]
display "B_WE=" %18.12f _b[W:e.hrate]
display "SE_LNPOP=" %18.12f _se[ln_population]
display "SE_LNDEN=" %18.12f _se[ln_pdensity]
display "SE_GINI=" %18.12f _se[gini]
display "SE_CONS=" %18.12f _se[_cons]
display "SE_WY=" %18.12f _se[W:hrate]
display "SE_WE=" %18.12f _se[W:e.hrate]
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Estimating rho using 2SLS residuals:")
  expect_manual_output_match(res, "Estimating rho using GS2SLS residuals:")
  expect_manual_output_match(res, "Wald chi2\\(4\\) = 276\\.72")
  expect_manual_output_match(res, "Pseudo R2\\s+=\\s+0\\.1736")
  expect_manual_output_match(res, "e\\.hrate")

  expect_manual_num_approx(res, "B_LNPOP", 0.1034997, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_LNDEN", 1.081404, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_GINI", 82.0687, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_CONS", -29.63033, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_WY", 0.1937419, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_WE", 0.3555443, rel_tol = 2e-3)
  expect_manual_num_approx(res, "SE_LNPOP", 0.2810656, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_LNDEN", 0.2520505, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_GINI", 5.658372, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_CONS", 3.070332, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_WY", 0.0654322, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_WE", 0.0786465, rel_tol = 1e-3)
})
