# Stata 19 Choice Models Reference Manual — cmmixlogit postestimation
# https://www.stata.com/manuals/cmcmmixlogitpostestimation.pdf
#
# Note: The PDF entry contains no worked `. ` examples; these tests verify the
# documented predict (pr, xb, scores), estat (ic, summarize, vce), and margins
# contracts on the inschoice dataset from [CM] cmmixlogit Example 1.

test_that("CM manual 005 cmmixlogit postestimation: predict pr/xb/scores, estat, margins", {
  res <- run_manual_example(
    c(
      'use "inschoice.dta", clear',
      "cmset id insurance",
      "quietly cmmixlogit choice premium, random(deductible)",
      "predict p_pr, pr",
      "predict p_xb, xb",
      "predict sc*, scores",
      "bysort id: egen p_sum = total(p_pr)",
      "summarize p_sum",
      'display "PSUM_MIN=" %12.8f r(min)',
      'display "PSUM_MAX=" %12.8f r(max)',
      'display "ESTAT_IC"',
      "estat ic",
      'display "ESTAT_SUM"',
      "estat summarize",
      'display "ESTAT_VCE"',
      "estat vce",
      'display "MARGINS_XB"',
      "margins, predict(xb)",
      "summarize p_xb",
      'display "PXB_MEAN=" %12.6f r(mean)',
      "confirm variable sc1"
    ),
    data = "inschoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-4)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-4)
  expect_manual_output_match(manual_section(res, "ESTAT_IC", "ESTAT_SUM"), "Akaike's information criterion|AIC")
  expect_manual_output_match(manual_section(res, "ESTAT_SUM", "ESTAT_VCE"), "premium")
  expect_manual_output_match(manual_section(res, "ESTAT_VCE", "MARGINS_XB"), "premium")
  expect_manual_output_match(manual_section(res, "MARGINS_XB"), "Predictive margins")
})
