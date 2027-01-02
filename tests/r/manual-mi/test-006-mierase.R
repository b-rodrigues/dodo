# Stata 19 Multiple-Imputation Reference Manual — mi erase
# https://www.stata.com/manuals/mimierase.pdf

test_that("mi erase deletes flongsep files and enforces clear when active in memory", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi convert flongsep mysep, clear",
      "capture mi erase mysep",
      'display "ACTIVE_RC=" _rc',
      "mi erase mysep, clear",
      'display "ERASED_OK=1"',
      "mi query",
      'display "STYLE_AFTER=[" r(style) "]"'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ACTIVE_RC"), 4)
  expect_equal(manual_num(res, "ERASED_OK"), 1)
  expect_identical(manual_tag(res, "STYLE_AFTER"), "[]")
  expect_manual_output_match(res, "files mysep\\.dta _1_mysep\\.dta _2_mysep\\.dta erased")
  expect_false(file.exists(file.path(res$workdir, "mysep.dta")))
  expect_false(file.exists(file.path(res$workdir, "_1_mysep.dta")))
  expect_false(file.exists(file.path(res$workdir, "_2_mysep.dta")))
})
