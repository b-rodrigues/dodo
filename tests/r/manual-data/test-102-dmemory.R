# Stata 19 Data Management Reference Manual — dmemory
# https://www.stata.com/manuals/dmemory.pdf
#
#   use "auto.dta"
#   memory

test_that("dmemory: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "memory"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Data\\s+3,182\\s+100,663,296")
  expect_manual_output_match(res, "Overhead\\s+1,081,344\\s+1,082,136")
})

test_that("dmemory: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

