# Stata 19 Data Management Reference Manual — dinspect
# https://www.stata.com/manuals/dinspect.pdf
#
#   use "auto.dta"
#   inspect mpg

test_that("dinspect: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "inspect mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "are\\s+21\\s+unique\\s+\\(different\\)\\s+values\\.\\s+The\\s+variable\\s+ranges\\s+from\\s+12\\s+to\\s+41,\\s+and\\s+we\\s+are\\s+provided\\s+with\\s+a\\s+small")
})

test_that("dinspect: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

