# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style save
# https://www.stata.com/manuals/tablescollectstylesave.pdf
#
# Quick-start syntax:
#   . collect style save mystyle
#   . collect style save mystyle, replace
#   . collect style save mystyle, name(c1) replace
# Stored results: s(collection), s(filename).

test_that("collectstylesave: manual quick start saves styles and layout to disk", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect style cell, nformat(%5.2f)",
      "collect style save mystyle",
      'display "COLL=" s(collection)',
      'display "FILE=" s(filename)',
      "collect style save mystyle, replace",
      "collect create c1",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style save mystyle2, name(c1) replace",
      'display "COLL2=" s(collection)',
      'display "FILE2=" s(filename)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "mystyle.stjson")))
  expect_true(file.exists(file.path(res$workdir, "mystyle2.stjson")))
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_true(grepl("mystyle\\.stjson$", manual_tag(res, "FILE")))
  expect_equal(manual_tag(res, "COLL2"), "c1")
  expect_true(grepl("mystyle2\\.stjson$", manual_tag(res, "FILE2")))
  expect_manual_output_match(res, "saved to file mystyle\\.stjson")
})
