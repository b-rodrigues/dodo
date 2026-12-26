# Stata 19 Base Reference Manual — storedresults
# https://www.stata.com/manuals/rstoredresults.pdf
#
#   use "auto4.dta"
#   describe
#   return list

test_that("storedresults: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto4.dta\"",
      "describe",
      "return list"
    )
    , data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("storedresults: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auto4")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

