# Stata 19 Base Reference Manual — ttest
# https://www.stata.com/manuals/rttest.pdf
#
#   use "auto.dta"
#   ttest mpg==20

test_that("ttest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "ttest mpg==20"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+5\\.785503\\s+19\\.9569\\s+22\\.63769")
})

