# Stata 19 Base Reference Manual — signrank
# https://www.stata.com/manuals/rsignrank.pdf
#
#   use "fuel.dta"
#   signrank mpg1 = mpg2

test_that("signrank: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fuel.dta\"",
      "signrank mpg1 = mpg2"
    )
    , data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Positive\\s+3\\s+13\\.5\\s+38\\.5")
  expect_manual_output_match(res, "Negative\\s+8\\s+63\\.5\\s+38\\.5")
  expect_manual_output_match(res, "Zero\\s+1\\s+1\\s+1")
  expect_manual_output_match(res, "All\\s+12\\s+78\\s+78")
})

test_that("signrank: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fuel")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

