# Stata 19 Base Reference Manual — stem
# https://www.stata.com/manuals/rstem.pdf
#
# Example 1:
#   use "auto.dta"
#   stem mpg
#   stem mpg, lines(2)
#
# Example 2:
#   use "auto.dta"
#   stem price, lines(1) digits(3)
#   stem price, round(100)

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

test_that("stem: Example 2 (price with lines/digits and round)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stem price, lines(1) digits(3)",
      "stem price, round(100)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # stem price, lines(1) digits(3)
  expect_manual_output_match(res, "Stem-and-leaf plot for price \\(Price\\)")
  expect_manual_output_match(res, "3\\*\\*\\*\\s+291,299,667,748,798,799,829,895,955,984,995")
  expect_manual_output_match(res, "4\\*\\*\\*\\s+010,060,082,099,172,181,187,195,296,389,424,425,453,482,499, \\.\\.\\. \\(26\\)")
  expect_manual_output_match(res, "5\\*\\*\\*\\s+079,104,172,189,222,379,397,705,719,788,798,799,886,899")
  expect_manual_output_match(res, "6\\*\\*\\*\\s+165,229,295,303,342,486,850")
  expect_manual_output_match(res, "7\\*\\*\\*\\s+140,827")
  expect_manual_output_match(res, "8\\*\\*\\*\\s+129,814")
  expect_manual_output_match(res, "9\\*\\*\\*\\s+690,735")
  expect_manual_output_match(res, "10\\*\\*\\*\\s+371,372")
  expect_manual_output_match(res, "11\\*\\*\\*\\s+385,497,995")
  expect_manual_output_match(res, "12\\*\\*\\*\\s+990")
  expect_manual_output_match(res, "13\\*\\*\\*\\s+466,594")
  expect_manual_output_match(res, "14\\*\\*\\*\\s+500")
  expect_manual_output_match(res, "15\\*\\*\\*\\s+906")
  # stem price, round(100)
  expect_manual_output_match(res, "price rounded to nearest multiple of 100")
  expect_manual_output_match(res, "plot in units of 100")
  expect_manual_output_match(res, "3\\*\\s+33778889")
  expect_manual_output_match(res, "4\\*\\s+00001112222344455555667777899")
  expect_manual_output_match(res, "5\\*\\s+11222447788899")
  expect_manual_output_match(res, "6\\*\\s+2233359")
  expect_manual_output_match(res, "7\\*\\s+18")
  expect_manual_output_match(res, "8\\*\\s+18")
  expect_manual_output_match(res, "9\\*\\s+77")
  expect_manual_output_match(res, "10\\*\\s+44")
  expect_manual_output_match(res, "11\\*\\s+45")
  expect_manual_output_match(res, "12\\*\\s+0")
  expect_manual_output_match(res, "13\\*\\s+056")
  expect_manual_output_match(res, "14\\*\\s+5")
  expect_manual_output_match(res, "15\\*\\s+9")
})

