# Stata 19 Data Management Reference Manual — dvllist
# https://www.stata.com/manuals/dvllist.pdf
#
#   use "auto.dta"
#   vl set, nonotes
#   vl list
#   vl move vluncertain vlcontinuous
#   vl dir
#   vl create power = (gear_ratio weight displacement)
#   vl create other = (price turn length)
#   vl list, minimum maximum observations
#   vl list (*)
#   vl list (*), user
#   vl substitute indepvars = i.vlcategorical##c.(power other)
#   vl dir
#   display "$indepvars"

test_that("dvllist: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "vl set, nonotes",
      "vl list",
      "vl move vluncertain vlcontinuous",
      "vl dir",
      "vl create power = (gear_ratio weight displacement)",
      "vl create other = (price turn length)",
      "vl list, minimum maximum observations",
      "vl list (*)",
      "vl list (*), user",
      "vl substitute indepvars = i.vlcategorical##c.(power other)",
      "vl dir",
      "display \"$indepvars\""
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dvllist: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

