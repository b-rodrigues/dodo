# Stata 19 Base Reference Manual — suregpostestimation
# https://www.stata.com/manuals/rsuregpostestimation.pdf
#
#   use "auto.dta"
#   sureg (price foreign length) (weight foreign length), small dfk
#   predict phat, equation(price)
#   predict what, equation(weight)
#   summarize price phat weight what

test_that("suregpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "sureg (price foreign length) (weight foreign length), small dfk",
      "predict phat, equation(price)",
      "predict what, equation(weight)",
      "summarize price phat weight what"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+2949\\.496\\s+3291\\s+15906")
  expect_manual_output_match(res, "phat\\s+74\\s+6165\\.257\\s+1656\\.407\\s+1639\\.872\\s+9398\\.138")
  expect_manual_output_match(res, "weight\\s+74\\s+3019\\.459\\s+777\\.1936\\s+1760\\s+4840")
  expect_manual_output_match(res, "what\\s+74\\s+3019\\.459\\s+736\\.9666\\s+1481\\.199\\s+4476\\.331")
})

test_that("suregpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

