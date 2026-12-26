# Stata 19 Base Reference Manual — stem
# https://www.stata.com/manuals/rstem.pdf
#
#   use "auto.dta"
#   stem mpg
#   stem mpg, lines(2)

test_that("stem: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stem mpg",
      "stem mpg, lines(2)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Stem-and-leaf plot for mpg \\(Mileage \\(mpg\\)\\)")
  expect_manual_output_match(res, "1t\\s+22")
  expect_manual_output_match(res, "1f\\s+44444455")
  expect_manual_output_match(res, "1s\\s+66667777")
  expect_manual_output_match(res, "1\\.\\s+88888888899999999")
  expect_manual_output_match(res, "4\\*\\s+1")
  expect_manual_output_match(res, "1\\*\\s+22444444")
  expect_manual_output_match(res, "1\\.\\s+556666777788888888899999999")
})

