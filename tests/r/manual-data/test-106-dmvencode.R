# Stata 19 Data Management Reference Manual — mvencode
# https://www.stata.com/manuals/dmvencode.pdf
#
# Example 1:
#   use "auto.dta"
#   mvencode _all, mv(1)
#   mvencode _all, mv(999)
#
# Example 2:
#   mvdecode _all, mv(999)

test_that("dmvencode: manual example 1 refuses to encode missing as an existing value", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "mvencode _all, mv(1)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "make: string variable ignored")
  expect_manual_output_match(res, "rep78: already 1 in\\s+2 observations")
  expect_manual_output_match(res, "foreign: already 1 in\\s+22 observations")
  expect_manual_output_match(res, "no action taken")
  expect_manual_output_match(res, "r\\(9\\)")
})

test_that("dmvencode: manual example 1 encodes missing values as 999", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "mvencode _all, mv(999)",
    "count if missing(rep78)",
    "count if rep78 == 999"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "make: string variable ignored")
  expect_manual_output_match(res, "rep78: 5 missing values")
  expect_manual_output_match(res, "^\\s*0\\s*$")
  expect_manual_output_match(res, "^\\s*5\\s*$")
})

test_that("dmvencode: manual example 2 decodes 999 back to missing", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "mvencode _all, mv(999)",
    "mvdecode _all, mv(999)",
    "count if missing(rep78)",
    "count if rep78 == 999"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "make: string variable ignored")
  expect_manual_output_match(res, "rep78: 5 missing values")
  expect_manual_output_match(res, "^\\s*5\\s*$")
  expect_manual_output_match(res, "^\\s*0\\s*$")
})

test_that("dmvencode: R oracle confirms auto's missing and value counts", {
  d <- manual_read_df("auto")
  expect_equal(sum(is.na(d$rep78)), 5L)
  expect_equal(sum(d$rep78 == 1, na.rm = TRUE), 2L)
  expect_equal(sum(d$foreign == 1, na.rm = TRUE), 22L)
  expect_true(is.character(d$make))
})
