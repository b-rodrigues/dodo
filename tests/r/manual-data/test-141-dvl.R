# Stata 19 Data Management Reference Manual — dvl
# https://www.stata.com/manuals/dvl.pdf
#
#   use "auto.dta"
#   vl set
#   vl list, minimum maximum observations
#   vl move vluncertain vlcontinuous
#   tabulate rep78
#   vl move (rep78) vlcontinuous
#   vl create power = (gear_ratio displacement weight)
#   vl create nonpower = (turn length rep78)
#   vl modify power = power + (length)
#   vl list (length), user

test_that("dvl: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "vl set",
      "vl list, minimum maximum observations",
      "vl move vluncertain vlcontinuous",
      "tabulate rep78",
      "vl move (rep78) vlcontinuous",
      "vl create power = (gear_ratio displacement weight)",
      "vl create nonpower = (turn length rep78)",
      "vl modify power = power + (length)",
      "vl list (length), user"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dvl: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

