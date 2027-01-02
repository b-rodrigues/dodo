# Manual entry: [SP] spivregress — Spatial autoregressive models with endogenous covariates
# URL: https://www.stata.com/manuals/spspivregress.pdf

test_that("spivregress gs2sls dvarlag + errorlag matches Stata 19 manual example", {
  code <- '
use dui_southern.dta, clear
spset
spmatrix create contiguity W
spivregress dui nondui vehicles i.dry (police = elect), dvarlag(W) errorlag(W)
display "B_POLICE=" %18.12f _b[police]
display "B_NONDUI=" %18.12f _b[nondui]
display "B_VEH=" %18.12f _b[vehicles]
display "B_DRY=" %18.12f _b[1.dry]
display "B_CONS=" %18.12f _b[_cons]
display "B_WY=" %18.12f _b[W:dui]
display "B_WE=" %18.12f _b[W:e.dui]
display "SE_POLICE=" %18.12f _se[police]
display "SE_NONDUI=" %18.12f _se[nondui]
display "SE_VEH=" %18.12f _se[vehicles]
display "SE_DRY=" %18.12f _se[1.dry]
display "SE_CONS=" %18.12f _se[_cons]
display "SE_WY=" %18.12f _se[W:dui]
display "SE_WE=" %18.12f _se[W:e.dui]
'
  res <- run_manual_example(code, data = c("dui_southern.dta", "dui_southern_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs = 1,422")
  expect_manual_output_match(res, "Wald chi2\\(5\\) = 4393\\.21")
  expect_manual_output_match(res, "Pseudo R2\\s+=\\s+0\\.7378")

  expect_manual_num_approx(res, "B_POLICE", -1.283189, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_NONDUI", -0.001833, rel_tol = 1e-4)
  expect_manual_num_approx(res, "B_VEH", 0.0906069, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_DRY", 0.4631025, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_CONS", 8.714745, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_WY", 0.3859225, rel_tol = 1e-5)
  expect_manual_num_approx(res, "B_WE", 0.2169234, rel_tol = 1e-4)
  expect_manual_num_approx(res, "SE_POLICE", 0.1138994, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_NONDUI", 0.0025467, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_VEH", 0.0045059, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_DRY", 0.076754, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_CONS", 1.060428, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_WY", 0.0194397, rel_tol = 1e-5)
  expect_manual_num_approx(res, "SE_WE", 0.0496595, rel_tol = 1e-5)
})
