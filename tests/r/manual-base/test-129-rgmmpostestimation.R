# Stata 19 Base Reference Manual — gmm postestimation
# https://www.stata.com/manuals/rgmmpostestimation.pdf
#
# Example 1 refits an exponential model of doctor visits by GMM and tests the
# overidentifying restrictions:
#   gmm (docvisits - exp({xb:private chronic female income} + {b0})),
#       instruments(private chronic female age black hispanic)
#   estat overid
#   display "J=" r(J)
#   display "J_DF=" r(J_df)
#   display "J_P=" r(J_p)

test_that("gmm postestimation: manual example 1 estat overid and stored J results", {
  res <- run_manual_example(
    c(
      'use "docvisits.dta", clear',
      "gmm (docvisits - exp({xb:private chronic female income} + {b0})), instruments(private chronic female age black hispanic)",
      "estat overid",
      'display "J=" r(J)',
      'display "J_DF=" r(J_df)',
      'display "J_P=" r(J_p)'
    ),
    data = "docvisits"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs\\s+=\\s+4,412")
  expect_manual_output_match(res, "Number of moments\\s+=\\s+7")
  expect_manual_output_match(res, "Test of overidentifying restriction:")
  expect_manual_output_match(res, "Hansen's J chi2\\(2\\) = 9\\.52598 \\(p = 0\\.0085\\)")

  expect_equal(manual_num(res, "J"), 9.52598, tolerance = 1e-4)
  expect_equal(manual_num(res, "J_DF"), 2)
  expect_equal(manual_num(res, "J_P"), 0.0085, tolerance = 5e-5)
})
