# Stata 19 Base Reference Manual — regresspostestimation
# https://www.stata.com/manuals/rregresspostestimation.pdf
#
#   use "auto.dta"
#   regress mpg weight foreign
#   predict pmpg
#   summarize pmpg mpg

test_that("regresspostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg weight foreign",
      "predict pmpg",
      "summarize pmpg mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+824\\.171761\\s+71\\s+11\\.608053\\s+R-squared\\s+=\\s+0\\.6627")
  expect_manual_output_match(res, "weight\\s+-\\.0065879\\s+\\.0006371\\s+-10\\.34\\s+0\\.000\\s+-\\.0078583\\s+-\\.0053175")
  expect_manual_output_match(res, "foreign\\s+-1\\.650029\\s+1\\.075994\\s+-1\\.53\\s+0\\.130\\s+-3\\.7955\\s+\\.4954422")
})

test_that("regresspostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

