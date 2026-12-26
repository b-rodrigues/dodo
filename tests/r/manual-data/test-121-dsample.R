# Stata 19 Data Management Reference Manual — dsample
# https://www.stata.com/manuals/dsample.pdf
#
#   use "nlswork.dta"
#   describe, short
#   sample 10
#   describe, short

test_that("dsample: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "describe, short",
      "sample 10",
      "describe, short"
    )
    , data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dsample: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nlswork")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 28534L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

