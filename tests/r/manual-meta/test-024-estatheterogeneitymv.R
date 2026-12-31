# Stata 19 Meta-Analysis Reference Manual — estat heterogeneity (mv)
# https://www.stata.com/manuals/metaestatheterogeneitymv.pdf

test_that("estat heterogeneity (mv) example 1: jwriley and subset jwriley(yb yc)", {
  res <- run_manual_example(
    c(
      'use "smokecess.dta", clear',
      "quietly meta mvregress y*, wcovvariables(v*) random(mle, covariance(exchangeable))",
      'display "JWR_ALL"',
      "estat heterogeneity, jwriley",
      'display "JWR_SUB"',
      "estat heterogeneity, jwriley(yb yc)",
      'display "ALL_HET"',
      "estat heterogeneity, all",
      'display "I2Q=" r(I2_Q)',
      'display "H2=" r(H2)'
    ),
    data = "smokecess"
  )

  expect_identical(res$status, 0L, info = res$output)

  ja <- manual_section(res, "JWR_ALL", "JWR_SUB")
  expect_manual_output_match(ja, "81\\.83")
  expect_manual_output_match(ja, "2\\.35")
  expect_manual_output_match(ja, "90\\.60")
  expect_manual_output_match(ja, "3\\.26")
  expect_manual_output_match(ja, "62\\.84")
  expect_manual_output_match(ja, "1\\.64")
  expect_manual_output_match(ja, "78\\.61")
  expect_manual_output_match(ja, "2\\.16")

  js <- manual_section(res, "JWR_SUB", "ALL_HET")
  expect_manual_output_match(js, "yb yc:")
  expect_manual_output_match(js, "86\\.02")
  expect_manual_output_match(js, "2\\.67")

  expect_true(is.finite(manual_num(res, "I2Q")))
  expect_true(is.finite(manual_num(res, "H2")))
})
