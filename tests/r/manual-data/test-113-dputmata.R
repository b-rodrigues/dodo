# Stata 19 Data Management Reference Manual — dputmata
# https://www.stata.com/manuals/dputmata.pdf
#
#   use "auto.dta", clear
#   regress mpg weight displacement
#   putmata y=mpg X=(weight displacement 1)
#   mata
#   _
#   mata: pinv(X)*X
#   do myfile

test_that("dputmata: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "regress mpg weight displacement",
      "putmata y=mpg X=(weight displacement 1)",
      "mata",
      "_",
      "mata: pinv(X)*X",
      "do myfile"
    )
    , 
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dputmata: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

