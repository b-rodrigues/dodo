# Stata 19 Data Management Reference Manual — separate
# https://www.stata.com/manuals/dseparate.pdf
#
# Example 1:
#   use "auto.dta"
#   separate mpg, by(foreign)
#   list mpg* foreign
#   qqplot mpg0 mpg1

test_that("dseparate: manual example 1 separates mpg by foreign", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "separate mpg, by(foreign)",
    "describe mpg0 mpg1",
    "list mpg* foreign",
    "qqplot mpg0 mpg1"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg0\\s+byte\\s+%8\\.0g\\s+mpg, foreign == Domestic")
  expect_manual_output_match(res, "mpg1\\s+byte\\s+%8\\.0g\\s+mpg, foreign == Foreign")
  expect_manual_output_match(res, "mpg\\s+mpg0\\s+mpg1\\s+foreign")
  expect_manual_output_match(res, "1\\.\\s+22\\s+22\\s+\\.\\s+Domestic")
  expect_manual_output_match(res, "2\\.\\s+17\\s+17\\s+\\.\\s+Domestic")
  expect_manual_output_match(res, "24\\.\\s+28\\s+28\\s+\\.\\s+Domestic")
  expect_manual_output_match(res, "73\\.\\s+25\\s+\\.\\s+25\\s+Foreign")
  expect_manual_output_match(res, "74\\.\\s+17\\s+\\.\\s+17\\s+Foreign")
})

test_that("dseparate: manual example reports the generated variable list", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "separate mpg, by(foreign)",
    "display \"VL=\" r(varlist)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  tag <- manual_tag(res, "VL")
  expect_match(tag, "mpg0")
  expect_match(tag, "mpg1")
  expect_equal(length(strsplit(tag, "\\s+")[[1]]), 2L)
})

test_that("dseparate: R oracle confirms domestic and foreign mpg counts", {
  d <- manual_read_df("auto")
  expect_equal(sum(d$foreign == 0, na.rm = TRUE), 52L)
  expect_equal(sum(d$foreign == 1, na.rm = TRUE), 22L)
  expect_equal(d$mpg[1], 22)
  expect_equal(d$mpg[73], 25)
  expect_equal(d$mpg[74], 17)
})
