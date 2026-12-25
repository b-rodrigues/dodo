# Stata 19 Base Reference Manual — display
# https://www.stata.com/manuals/rdisplay.pdf
#
# Example 1 uses display as a hand calculator (and variable/scalar indexing):
#   display sqrt(2)/2
#   display normal(-1.1)
#   di (57.2-3)/(12-2)
#   display myvar/10
#   display myvar[10]/2
# The manual's illustrative myvar has myvar[1] = 70 and myvar[10] = 7.

test_that("display: manual example 1 hand-calculator expressions", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 10",
      "generate myvar = 0",
      "replace myvar = 70 in 1",
      "replace myvar = 7 in 10",
      "display sqrt(2)/2",
      "display normal(-1.1)",
      "di (57.2-3)/(12-2)",
      "display myvar/10",
      "display myvar[10]/2"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "^\\s*\\.70710678\\s*$")
  expect_manual_output_match(res, "^\\s*\\.13566606\\s*$")
  expect_manual_output_match(res, "^\\s*5\\.42\\s*$")
  expect_manual_output_match(res, "^\\s*7\\s*$")
  expect_manual_output_match(res, "^\\s*3\\.5\\s*$")
})

test_that("display: R oracle reproduces the manual hand-calculator results", {
  expect_equal(sqrt(2) / 2, 0.70710678, tolerance = 5e-9)
  expect_equal(pnorm(-1.1), 0.13566606, tolerance = 5e-9)
  expect_equal((57.2 - 3) / (12 - 2), 5.42, tolerance = 1e-12)
  expect_equal(70 / 10, 7)
  expect_equal(7 / 2, 3.5)
})
