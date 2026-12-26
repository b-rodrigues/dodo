# Stata 19 Base Reference Manual — prtest
# https://www.stata.com/manuals/rprtest.pdf
#
#   use "auto.dta"
#   prtest foreign == 0.4

test_that("prtest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "prtest foreign == 0.4"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+proportion\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "foreign\\s+\\.2972973\\s+\\.0531331\\s+\\.1931583\\s+\\.4014363")
})

test_that("prtest: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

