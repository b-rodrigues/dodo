# Stata 19 Customizable Tables and Collected Results Reference Manual — collect levelsof
# https://www.stata.com/manuals/tablescollectlevelsof.pdf
#
# Manual example in Collection principles:
#   . sysuse auto
#   . collect clear
#   . collect: regress mpg displacement i.foreign
#   . collect levelsof colname
#   Collection: default
#    Dimension: colname
#       Levels: displacement 0.foreign 1.foreign _cons
# Stored results: s(collection), s(dimname), s(levels).

test_that("collectlevelsof: list levels of the colname dimension", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "quietly: collect: regress mpg displacement i.foreign",
      "collect levelsof colname",
      'display "COLL=" s(collection)',
      'display "DIM=" s(dimname)',
      'display "LEVELS=" s(levels)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: default")
  expect_manual_output_match(res, "Dimension: colname")
  expect_manual_output_match(res, "Levels:\\s+displacement\\s+0\\.foreign\\s+1\\.foreign\\s+_cons")
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(manual_tag(res, "DIM"), "colname")
  expect_true(grepl("displacement", manual_tag(res, "LEVELS")))
  expect_true(grepl("0\\.foreign", manual_tag(res, "LEVELS")))
  expect_true(grepl("1\\.foreign", manual_tag(res, "LEVELS")))
})

test_that("collectlevelsof: name() selects another collection", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), name(c2) tags(dim1[a])",
      "collect levelsof result, name(c2)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: c2")
  expect_manual_output_match(res, "Dimension: result")
  expect_manual_output_match(res, "mean")
})
