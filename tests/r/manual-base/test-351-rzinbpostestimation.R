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
  expect_equal(manual_num(res, "ZINB_PRED_N"), 250)
  expect_manual_output_match(res, "Average marginal effects")
})
