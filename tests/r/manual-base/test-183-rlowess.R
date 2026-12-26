# Stata 19 Base Reference Manual — lowess
# https://www.stata.com/manuals/rlowess.pdf
#
#   use "lowess1.dta"
#   lowess h1 depth
#   lowess h1 depth, bwidth(.4)

test_that("lowess: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lowess1.dta\"",
      "lowess h1 depth",
      "lowess h1 depth, bwidth(.4)"
    )
    , data = c("lowess1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("lowess: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lowess1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

