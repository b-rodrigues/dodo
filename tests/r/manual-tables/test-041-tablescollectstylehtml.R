# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style html
# https://www.stata.com/manuals/tablescollectstylehtml.pdf
#
# Quick-start syntax:
#   . collect style html, useth
#   . collect style html
# Stored results: s(collection). collect query html stores s(useth), s(bcollapse).

test_that("collectstylehtml: manual quick start sets and clears HTML header styles", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect style html, useth",
      'display "COLL=" s(collection)',
      "collect query html",
      'display "USETH=" s(useth)',
      'display "BCOLLAPSE=" s(bcollapse)',
      "collect export table1.html",
      "collect style html",
      "collect query html",
      'display "USETH2=" s(useth)',
      'display "BCOLLAPSE2=" s(bcollapse)',
      "collect export table2.html"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(tolower(manual_tag(res, "USETH")), "true")
  expect_equal(tolower(manual_tag(res, "BCOLLAPSE")), "true")
  expect_equal(tolower(manual_tag(res, "USETH2")), "false")
  expect_equal(tolower(manual_tag(res, "BCOLLAPSE2")), "true")
  expect_true(file.exists(file.path(res$workdir, "table1.html")))
  expect_true(file.exists(file.path(res$workdir, "table2.html")))

  if (file.exists(file.path(res$workdir, "table1.html"))) {
    html1 <- paste(readLines(file.path(res$workdir, "table1.html"), warn = FALSE), collapse = "\n")
    expect_true(grepl("<th", html1, ignore.case = TRUE))
  }
  if (file.exists(file.path(res$workdir, "table2.html"))) {
    html2 <- paste(readLines(file.path(res$workdir, "table2.html"), warn = FALSE), collapse = "\n")
    expect_false(grepl("<th", html2, ignore.case = TRUE))
  }
})
