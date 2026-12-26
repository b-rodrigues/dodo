# Stata 19 Base Reference Manual — qregpostestimation
# https://www.stata.com/manuals/rqregpostestimation.pdf
#
#   use "auto.dta"
#   qreg price weight length foreign, quantile(.25)
#   predict q25
#   qreg price weight length foreign, quantile(.75)
#   predict q75
#   generate iqr1 = q75 - q25
#   iqreg price weight length foreign, quantile(.25 .75)
#   predict iqr2
#   predict stdp, stdp
#   scatter iqr2 length
#   twoway contour iqr2 weight length, level(10)

test_that("qregpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "qreg price weight length foreign, quantile(.25)",
      "predict q25",
      "qreg price weight length foreign, quantile(.75)",
      "predict q75",
      "generate iqr1 = q75 - q25",
      "iqreg price weight length foreign, quantile(.25 .75)",
      "predict iqr2",
      "predict stdp, stdp",
      "scatter iqr2 length",
      "twoway contour iqr2 weight length, level(10)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("qregpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

