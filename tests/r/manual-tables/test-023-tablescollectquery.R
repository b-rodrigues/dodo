# Stata 19 Customizable Tables and Collected Results Reference Manual — collect query
# https://www.stata.com/manuals/tablescollectquery.pdf
#
# Quick start/remarks:
#   collect query layout
#   collect query autolevels dim1
#   collect query row / column / table / header / html / putdocx / putpdf /
#       smcl / tex / txt / showbase / showempty / showomit / cell / cons /
#       stars / title / notes / composite

test_that("collectquery: query layout, autolevels, and style properties", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect query layout",
      "collect query autolevels result",
      "collect query row",
      "collect query column",
      "collect query table",
      "collect query cons",
      "collect query title",
      "collect query notes",
      "collect query composite"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Rows:\\s+colname")
  expect_manual_output_match(res, "Columns:\\s+result")
  expect_manual_output_match(res, "Collection: default")
  expect_manual_output_match(res, "_r_b")
  expect_manual_output_match(res, "_r_se")
})

test_that("collectquery: query title, notes, and stars after setting them", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_p: regress bpsystol bmi age",
      'collect title "Query title check"',
      'collect notes "Query note check"',
      'collect stars _r_p 0.01 "***" 0.05 "**" 0.1 "*"',
      "collect query title",
      "collect query notes",
      "collect query stars",
      "collect query showbase",
      "collect query showempty",
      "collect query showomit",
      "collect query putdocx",
      "collect query putpdf",
      "collect query html",
      "collect query smcl",
      "collect query tex",
      "collect query txt"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Query title check")
  expect_manual_output_match(res, "Query note check")
  expect_manual_output_match(res, "0\\.01")
  expect_manual_output_match(res, "0\\.05")
  expect_manual_output_match(res, "0\\.1")
  expect_manual_output_match(res, "\\*\\*\\*")
})
