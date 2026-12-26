# Stata 19 Base Reference Manual — lpoly
# https://www.stata.com/manuals/rlpoly.pdf
#
#   use "motorcycle.dta"
#   lpoly accel time, degree(3)

test_that("lpoly: manual example output", {
  res <- run_manual_example(
    c(
      "use \"motorcycle.dta\"",
      "lpoly accel time, degree(3)"
    )
    , data = c("motorcycle")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("lpoly: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("motorcycle")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

