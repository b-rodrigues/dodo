# Stata 19 Base Reference Manual — totalpostestimation
# https://www.stata.com/manuals/rtotalpostestimation.pdf
#
#   use "total.dta"
#   total heartatk [pw=swgt], over(sex)
#   test heartatk@1.sex = 2 * heartatk@2.sex

test_that("totalpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"total.dta\"",
      "total heartatk [pw=swgt], over(sex)",
      "test heartatk@1.sex = 2 * heartatk@2.sex"
    )
    , data = c("total")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("totalpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("total")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

