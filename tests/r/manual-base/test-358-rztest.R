# Stata 19 Base Reference Manual — ztest
# https://www.stata.com/manuals/rztest.pdf
#
#   use "auto.dta"
#   ztest mpg==20, sd(6)

test_that("ztest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "ztest mpg==20, sd(6)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6974858\\s+6\\s+19\\.93025\\s+22\\.66434")
})

