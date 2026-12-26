# Stata 19 Base Reference Manual — lnskew0
# https://www.stata.com/manuals/rlnskew0.pdf
#
#   use "auto.dta"
#   lnskew0 lnmpg = mpg
#   describe lnmpg
#   use "auto,.dta", clear
#   lnskew0 lnmpg = mpg, level(95)

test_that("lnskew0: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "lnskew0 lnmpg = mpg",
      "describe lnmpg",
      "use \"auto,.dta\", clear",
      "lnskew0 lnmpg = mpg, level(95)"
    )
    , data = c("auto,")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("lnskew0: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

