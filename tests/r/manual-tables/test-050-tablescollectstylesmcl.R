# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style smcl
# https://www.stata.com/manuals/tablescollectstylesmcl.pdf
#
# Quick-start syntax:
#   . collect style smcl, wrapnotes
#   . collect style smcl
# Stored results: s(collection). collect query smcl stores s(wrapnotes).

test_that("collectstylesmcl: manual quick start toggles note wrapping and clears styles", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style smcl, nowrapnotes",
      'display "COLL=" s(collection)',
      "collect query smcl",
      'display "WRAP=" s(wrapnotes)',
      "collect style smcl, wrapnotes",
      "collect query smcl",
      'display "WRAP2=" s(wrapnotes)',
      "collect style smcl",
      "collect query smcl",
      'display "WRAP3=" s(wrapnotes)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(tolower(manual_tag(res, "WRAP")), "false")
  expect_equal(tolower(manual_tag(res, "WRAP2")), "true")
  expect_equal(tolower(manual_tag(res, "WRAP3")), "true")
})
