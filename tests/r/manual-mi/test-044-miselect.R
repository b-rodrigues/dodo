# Stata 19 Multiple-Imputation Reference Manual — mi select
# https://www.stata.com/manuals/mimiselect.pdf

test_that("mi select init and mi select # work inside preserve/restore loop", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "quietly mi query",
      "local M = r(M)",
      "preserve",
      "mi select init",
      'local priorcmd "`r(priorcmd)\'"',
      "forvalues m = 1/`M' {",
      "    mi select `m'",
      "    summarize b",
      '    display "SEL_M`m\'=" %12.6f r(mean)',
      "    `priorcmd'",
      "}",
      "restore",
      "mi query",
      'display "AFTER_STYLE=" r(style)',
      'display "AFTER_M=" r(M)'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "SEL_M1"), mean(c(2, 4.5)), tolerance = 1e-6)
  expect_equal(manual_num(res, "SEL_M2"), mean(c(2, 5.5)), tolerance = 1e-6)
  expect_identical(manual_tag(res, "AFTER_STYLE"), "wide")
  expect_equal(manual_num(res, "AFTER_M"), 2)
})
