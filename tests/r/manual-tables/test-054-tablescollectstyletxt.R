# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style txt
# https://www.stata.com/manuals/tablescollectstyletxt.pdf
#
# Quick-start syntax:
#   . collect style txt, wrapnotes
#   . collect style txt
# Stored results: s(collection). collect query txt stores s(wrapnotes).

test_that("collectstyletxt: manual quick start toggles note wrapping and clears styles", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style txt, nowrapnotes",
      'display "COLL=" s(collection)',
      "collect query txt",
      'display "WRAP=" s(wrapnotes)',
      "collect style txt, wrapnotes",
      "collect query txt",
      'display "WRAP2=" s(wrapnotes)',
      "collect style txt",
      "collect query txt",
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
