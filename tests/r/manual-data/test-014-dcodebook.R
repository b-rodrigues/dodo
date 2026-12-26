# Stata 19 Data Management Reference Manual — dcodebook
# https://www.stata.com/manuals/dcodebook.pdf
#
#   use "educ3.dta"
#   codebook fips division, all

test_that("dcodebook: manual example output", {
  res <- run_manual_example(
    c(
      "use \"educ3.dta\"",
      "codebook fips division, all"
    )
    , data = c("educ3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcodebook: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("educ3")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

