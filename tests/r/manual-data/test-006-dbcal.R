# Stata 19 Data Management Reference Manual — dbcal
# https://www.stata.com/manuals/dbcal.pdf
#
#   bcal check
#   bcal dir
#   bcal describe simple
#   use "sp500.dta", clear
#   bcal create sp500, from(date) purpose(S&P 500 for 2001) generate(bizdate)

test_that("dbcal: manual example output", {
  res <- run_manual_example(
    c(
      "bcal check",
      "bcal dir",
      "bcal describe simple",
      "use \"sp500.dta\", clear",
      "bcal create sp500, from(date) purpose(S&P 500 for 2001) generate(bizdate)"
    )
    , data = c("sp500")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "range\\s+2001jan02\\s+2001dec31")
})

test_that("dbcal: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sp500")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

