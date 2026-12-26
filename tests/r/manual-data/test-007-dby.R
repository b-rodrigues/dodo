# Stata 19 Data Management Reference Manual — dby
# https://www.stata.com/manuals/dby.pdf
#
#   use "autornd.dta"
#   keep in 1/20
#   by mpg: egen mean_w = mean(weight)
#   sort mpg
#   by mpg: egen mean_w = mean(weight)
#   list

test_that("dby: manual example output", {
  res <- run_manual_example(
    c(
      "use \"autornd.dta\"",
      "keep in 1/20",
      "by mpg: egen mean_w = mean(weight)",
      "sort mpg",
      "by mpg: egen mean_w = mean(weight)",
      "list"
    )
    , data = c("autornd")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dby: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("autornd")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

