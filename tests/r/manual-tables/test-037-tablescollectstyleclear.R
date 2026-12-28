# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style clear
# https://www.stata.com/manuals/tablescollectstyleclear.pdf
#
# Remarks:
#   collect style clear clears all collection styles defined in the current
#   collection, including the default style, and specifies that collect use an
#   empty style. Stored result: s(collection).

test_that("collectstyleclear: manual example removes cell formatting", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style cell, nformat(%5.2f)",
      "collect style clear",
      'display "COLL=" s(collection)',
      "collect layout (colname) (result[_r_b])"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096")
  expect_manual_output_no_match(res, "Age \\(years\\)\\s+0\\.64")
})

test_that("collectstyleclear: clearing styles leaves other collections untouched", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style cell, nformat(%5.2f)",
      "collect create c2",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style clear",
      'display "COLL=" s(collection)',
      "collect preview",
      "collect set default",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "c2")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.64")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.41")
})
