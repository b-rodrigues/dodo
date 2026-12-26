# Stata 19 Base Reference Manual — oneway
# https://www.stata.com/manuals/roneway.pdf
#
#   use "apple.dta"
#   describe
#   list, abbreviate(10)
#   oneway weight treatment

test_that("oneway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"apple.dta\"",
      "describe",
      "list, abbreviate(10)",
      "oneway weight treatment"
    )
    , data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("oneway: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("apple")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 10L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

