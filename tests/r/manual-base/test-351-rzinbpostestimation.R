# Stata 19 Base Reference Manual — zinb postestimation
# https://www.stata.com/manuals/rzinbpostestimation.pdf
#
# Uses [R] zinb Example 1 on fish.dta and exercises predict and margins:
#   use fish.dta
#   zinb count persons livebait, inflate(child camper)
#   predict pr, pr
#   margins, dydx(child camper) predict(pr)

test_that("zinbpostestimation: predict and margins after manual zinb example", {
  res <- run_manual_example(
    c(
      'use "fish.dta", clear',
      "zinb count persons livebait, inflate(child camper)",
      "predict pr, pr",
      "count if !missing(pr)",
      'display "ZINB_PRED_N=" r(N)',
      "margins, dydx(child camper) predict(pr)"
    ),
    data = "fish"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Zero-inflated negative binomial regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*250")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-401\\.5478")
  expect_manual_output_match(res, "persons\\s+\\.9742984\\s+\\.1034938")
  expect_manual_output_match(res, "livebait\\s+1\\.557523\\s+\\.4124424")
  expect_manual_output_match(res, "child\\s+3\\.185999\\s+\\.7468551")
  expect_manual_output_match(res, "camper\\s+-2\\.020951\\s+\\.872054")
  expect_manual_output_match(res, "alpha\\s+1\\.667029\\s+\\.3028685")
  expect_equal(manual_num(res, "ZINB_PRED_N"), 250)
  expect_manual_output_match(res, "Average marginal effects")
  expect_manual_output_match(res, "Expression:\\s+Pr\\(count=0\\),\\s+predict\\(pr\\)")
  expect_manual_output_match(res, "child\\s+\\.257531\\s+\\.029941\\s+8\\.60\\s+0\\.000\\s+\\.1988477\\s+\\.3162144")
  # Approx (1e-6): last-digit CI rounding (-.2621278 vs -.2621277).
  expect_manual_row_approx(res, "^\\s*camper\\s+", c(-0.1633578, 0.0503938, -3.24, 0.001, -0.2621277, -0.0645878), tol = 1e-6)
})
