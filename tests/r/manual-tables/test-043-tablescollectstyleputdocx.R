# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style putdocx
# https://www.stata.com/manuals/tablescollectstyleputdocx.pdf
#
# Quick-start syntax:
#   . collect style putdocx, width(80%) halign(right)
#   . collect style putdocx, width(80%) halign(right) name(c2)
#   . collect style putdocx
# Stored results: s(collection). collect query putdocx stores s(width),
# s(halign), s(layout), and other table properties.

test_that("collectstyleputdocx: manual quick start sets and clears table styles", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style putdocx, width(80%) halign(right)",
      'display "COLL=" s(collection)',
      "collect query putdocx",
      'display "WIDTH=" s(width)',
      'display "HALIGN=" s(halign)',
      "collect style putdocx",
      "collect query putdocx",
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
  expect_true(grepl("100", manual_tag(res, "WIDTH2")))
  expect_equal(tolower(manual_tag(res, "HALIGN2")), "left")
})

test_that("collectstyleputdocx: name() applies styles to another collection", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect create c2",
      "quietly: collect _r_b: regress bpsystol age weight",
      "collect style putdocx, width(80%) halign(right) name(c2)",
      'display "COLL=" s(collection)',
      "collect query putdocx, name(c2)",
      'display "WIDTH=" s(width)',
      'display "HALIGN=" s(halign)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "c2")
  expect_true(grepl("80", manual_tag(res, "WIDTH")))
  expect_equal(tolower(manual_tag(res, "HALIGN")), "right")
})
