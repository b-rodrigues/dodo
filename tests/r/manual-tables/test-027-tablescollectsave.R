# Stata 19 Customizable Tables and Collected Results Reference Manual — collect save
# https://www.stata.com/manuals/tablescollectsave.pdf
#
# Remarks examples:
#   . collect save              -> default.stjson
#   . collect save means
#   . collect save, name(c1) replace
# Stored results: s(collection) name of saved collection; s(filename) name of file.

test_that("collectsave: save current collection with default and custom filenames", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), tags(dim1[a])",
      "collect save",
      'display "COLL=" s(collection)',
      'display "FILE=" s(filename)',
      "collect save means",
      'display "FILE2=" s(filename)',
      "collect use means, replace",
      'display "CUR3=" s(current)',
      'display "FILE3=" s(filename)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "default.stjson")))
  expect_true(file.exists(file.path(res$workdir, "means.stjson")))
  expect_manual_output_match(res, "saved to file default\\.stjson")
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_true(grepl("default", manual_tag(res, "FILE")))
  expect_true(grepl("means", manual_tag(res, "FILE2")))
  expect_true(grepl("means", manual_tag(res, "FILE3")))
})

test_that("collectsave: name() saves another collection and replace overwrites", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), name(c1) tags(dim1[a])",
      "collect save, name(c1) replace",
      'display "COLL=" s(collection)',
      'display "FILE=" s(filename)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "c1.stjson")))
  expect_equal(manual_tag(res, "COLL"), "c1")
  expect_true(grepl("c1", manual_tag(res, "FILE")))
})
