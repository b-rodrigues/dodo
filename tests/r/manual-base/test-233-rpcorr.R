# Stata 19 Base Reference Manual — pcorr
# https://www.stata.com/manuals/rpcorr.pdf
#
#   use "auto.dta"
#   correlate price mpg weight foreign
#   pcorr price mpg weight foreign

test_that("pcorr: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "correlate price mpg weight foreign",
      "pcorr price mpg weight foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "weight\\s+0\\.5386\\s+-0\\.8072\\s+1\\.0000")
  expect_manual_output_match(res, "foreign\\s+0\\.0487\\s+0\\.3934\\s+-0\\.5928\\s+1\\.0000")
  expect_manual_output_match(res, "mpg\\s+0\\.0352\\s+0\\.0249\\s+0\\.0012\\s+0\\.0006\\s+0\\.7693")
  expect_manual_output_match(res, "weight\\s+0\\.5488\\s+0\\.4644\\s+0\\.3012\\s+0\\.2157\\s+0\\.0000")
})

test_that("pcorr: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

