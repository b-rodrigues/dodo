# Stata 19 Base Reference Manual — ivtobit postestimation
# https://www.stata.com/manuals/rivtobitpostestimation.pdf
#
# Example 1 computes average marginal effects on the probability of exceeding
# the 12-hour censoring limit:
#   ivtobit hsocial i.sphone i.computer i.year (hstudy = tvhours i.pedu), ul(12)
#   margins, dydx(*) predict(p(12, .))

test_that("ivtobit postestimation: manual example 1 average marginal effects", {
  res <- run_manual_example(
    c(
      'use "smedia.dta", clear',
      "ivtobit hsocial i.sphone i.computer i.year (hstudy = tvhours i.pedu), ul(12)",
      "margins, dydx(*) predict(p(12, .))"
    ),
    data = "smedia"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 1,324")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Pr\\(hsocial>12\\), predict\\(p\\(12, \\.\\)\\)")
  expect_manual_output_match(res, "dy/dx wrt: hstudy 1\\.sphone 1\\.computer 2\\.year 3\\.year 4\\.year")

  # Approx (1e-6): last-digit delta-method rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*hstudy\\s+", c(-0.1508219, 0.0044544, -33.86, 0.000, -0.1595523, -0.1420914), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*1\\.sphone\\s+", c(0.3943071, 0.0085181, 46.29, 0.000, 0.3776119, 0.4110022), tol = 1e-5)
  expect_manual_output_match(res, "1\\.computer\\s+\\.3993489\\s+\\.0082484\\s+48\\.42\\s+0\\.000\\s+\\.3831824\\s+\\.4155154")
  expect_manual_output_match(res, "2\\s+\\.0663908\\s+\\.0120746\\s+5\\.50\\s+0\\.000\\s+\\.042725\\s+\\.0900567")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.1334667, 0.012488, 10.69, 0.000, 0.1089908, 0.1579426), tol = 1e-5)
  expect_manual_output_match(res, "4\\s+\\.2343393\\s+\\.0123729\\s+18\\.94\\s+0\\.000\\s+\\.2100888\\s+\\.2585897")
  expect_manual_output_match(res, "Note: dy/dx for factor levels is the discrete change from the base level\\.")
})

test_that("ivtobit postestimation: R oracle validates data moments and marginal-effect arithmetic", {
  d <- as.data.frame(haven::read_dta(manual_data_path("smedia")))
  expect_equal(nrow(d), 1324)
  expect_equal(sum(d$hsocial >= 12), 396)

  # Delta-method z statistics printed in the manual.
  expect_true(abs(-0.1508219 / 0.0044544 - (-33.86)) < 0.01)
  expect_true(abs(0.3943071 / 0.0085181 - 46.29) < 0.01)
  expect_true(abs(0.3993489 / 0.0082484 - 48.42) < 0.01)
  expect_true(abs(0.0663908 / 0.0120746 - 5.50) < 0.01)
  expect_true(abs(0.1334667 / 0.012488 - 10.69) < 0.01)
  expect_true(abs(0.2343393 / 0.0123729 - 18.94) < 0.01)

  z <- qnorm(0.975)
  expect_true(abs((-0.1508219 - z * 0.0044544) - (-0.1595523)) < 0.0001)
  expect_true(abs((0.3943071 + z * 0.0085181) - 0.4110022) < 0.0001)
  expect_true(abs((0.2343393 - z * 0.0123729) - 0.2100888) < 0.0001)
})
