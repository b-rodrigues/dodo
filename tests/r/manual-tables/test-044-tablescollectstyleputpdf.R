# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style putpdf
# https://www.stata.com/manuals/tablescollectstyleputpdf.pdf
#
# Quick-start syntax:
#   . collect style putpdf, halign(right)
#   . collect style putpdf, halign(right) name(c2)
#   . collect style putpdf
# Stored results: s(collection). collect query putpdf stores s(width),
# s(indent), s(halign), and spacing properties.

test_that("collectstyleputpdf: manual quick start sets and clears PDF table styles", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style putpdf, halign(right) width(80%) indent(0.5in) spacing(before, 12pt) spacing(after, 6pt)",
      'display "COLL=" s(collection)',
      "collect query putpdf",
      'display "WIDTH=" s(width)',
      'display "HALIGN=" s(halign)',
      'display "INDENT=" s(indent)',
      'display "BEFORE=" s(spacing before)',
      'display "AFTER=" s(spacing after)',
      "collect style putpdf",
      "collect query putpdf",
      'display "WIDTH2=" s(width)',
      'display "HALIGN2=" s(halign)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_true(grepl("80", manual_tag(res, "WIDTH")))
  expect_equal(tolower(manual_tag(res, "HALIGN")), "right")
  expect_true(grepl("0\\.5", manual_tag(res, "INDENT")))
  expect_true(grepl("12", manual_tag(res, "BEFORE")))
  expect_true(grepl("6", manual_tag(res, "AFTER")))
  expect_true(grepl("100", manual_tag(res, "WIDTH2")))
  expect_equal(tolower(manual_tag(res, "HALIGN2")), "left")
})

test_that("collectstyleputpdf: name() applies styles to another collection", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect create c2",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style putpdf, halign(right) name(c2)",
      'display "COLL=" s(collection)',
      "collect query putpdf, name(c2)",
      'display "HALIGN=" s(halign)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "c2")
  expect_equal(tolower(manual_tag(res, "HALIGN")), "right")
})
