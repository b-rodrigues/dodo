# Stata 19 Base Reference Manual — regresspostestimationdiagnosticplots
# https://www.stata.com/manuals/rregresspostestimationdiagnosticplots.pdf
#
#   use "auto.dta"
#   regress price weight foreign##c.mpg
#   rvfplot, yline(0)

test_that("regresspostestimationdiagnosticplots: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress price weight foreign##c.mpg",
      "rvfplot, yline(0)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+350319665\\s+4\\s+87579916\\.3\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+284745731\\s+69\\s+4126749\\.72\\s+R-squared\\s+=\\s+0\\.5516")
  expect_manual_output_match(res, "weight\\s+4\\.613589\\s+\\.7254961\\s+6\\.36\\s+0\\.000\\s+3\\.166263\\s+6\\.060914")
  expect_manual_output_match(res, "Foreign\\s+11240\\.33\\s+2751\\.681\\s+4\\.08\\s+0\\.000\\s+5750\\.878\\s+16729\\.78")
})

test_that("regresspostestimationdiagnosticplots: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

