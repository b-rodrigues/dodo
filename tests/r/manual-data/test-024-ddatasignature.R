# Stata 19 Data Management Reference Manual — datasignature
# https://www.stata.com/manuals/ddatasignature.pdf
#
# Example 1 reports the data signature of the loaded dataset:
#   use auto
#   datasignature

test_that("datasignature: manual example 1 reports data signature", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "datasignature"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "74:12\\(71728\\):3831085005:1395876116")
})

test_that("datasignature: R oracle validates the auto signature dimensions", {
  d <- as.data.frame(manual_auto_df())
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
})
