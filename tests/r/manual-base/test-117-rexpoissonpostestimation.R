# Stata 19 Base Reference Manual — expoisson postestimation
# https://www.stata.com/manuals/rexpoissonpostestimation.pdf
#
# Example 1:
#   use smokes
#   expoisson cases smokes, exposure(peryrs) irr nolog
#   estat se, irr

test_that("expoisson postestimation: manual example 1 asymptotic IRR standard errors", {
  res <- run_manual_example(
    c(
      'use "smokes.dta", clear',
      "expoisson cases smokes, exposure(peryrs) irr nolog",
      "estat se, irr"
    ),
    data = "smokes"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Exact Poisson regression\\s+Number of obs = 7")
  expect_manual_output_match(res, "smokes\\s+1\\.077718\\s+797\\.4\\s+0\\.0000\\s+1\\.04552\\s+1\\.111866")
  expect_manual_output_match(res, "ln\\(peryrs\\)\\s+1 \\(exposure\\)")
  expect_manual_output_match(res, "IRR\\s+Std\\. err\\.")
  expect_manual_output_match(res, "smokes\\s+1\\.077718\\s+\\.0168547")
})

test_that("expoisson postestimation: R oracle confirms the asymptotic IRR and delta SE", {
  s <- as.data.frame(haven::read_dta(manual_data_path("smokes")))
  expect_equal(dim(s), c(7L, 3L))
  fit <- glm(cases ~ smokes + offset(log(peryrs)), data = s,
             family = poisson())
  expect_equal(unname(exp(coef(fit)[2])), 1.077718, tolerance = 5e-7)
  irr_se <- unname(exp(coef(fit)[2]) * sqrt(vcov(fit)[2, 2]))
  expect_equal(irr_se, 0.0168547, tolerance = 5e-7)
})
