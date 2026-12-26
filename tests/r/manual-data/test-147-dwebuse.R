# Stata 19 Data Management Reference Manual — dwebuse
# https://www.stata.com/manuals/dwebuse.pdf
#
#   use "lifeexp.dta"
#   use "lifeexp.dta"
#   webuse lifeexp
#   notes
#   webuse set http://www.zzz.edu/users/~sue
#   webuse set http://www.zzz.edu/users/~sue/
#   webuse set www.zzz.edu/users/~sue
#   webuse set

test_that("dwebuse: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lifeexp.dta\"",
      "use \"lifeexp.dta\"",
      "webuse lifeexp",
      "notes",
      "webuse set http://www.zzz.edu/users/~sue",
      "webuse set http://www.zzz.edu/users/~sue/",
      "webuse set www.zzz.edu/users/~sue",
      "webuse set"
    )
    , data = c("lifeexp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dwebuse: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lifeexp")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

