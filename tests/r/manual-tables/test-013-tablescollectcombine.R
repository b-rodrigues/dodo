# Stata 19 Customizable Tables and Collected Results Reference Manual — collect combine
# https://www.stata.com/manuals/tablescollectcombine.pdf
#
# Quick start/remarks syntax:
#   collect combine newc = c1 c2 c3
#   collect combine newc = c1 c2 c3, layout(right)
#   collect combine newc = c1 c2 c3, layout(right) style(right)
# Stored results: s(current) name of new collection; s(collections) list of
# combined collections.

test_that("collectcombine: combine collections and report stored macros", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "collect clear",
      "summarize mpg",
      "collect get r(mean), name(c1) tags(dim1[first])",
      "summarize weight",
      "collect get r(mean), name(c2) tags(dim2[second])",
      "collect combine new = c1 c2",
      'display "CUR=" s(current)',
      'display "COLLS=" s(collections)',
      "collect layout (dim1 dim2) (result[mean])",
      "collect combine new2 = c1 c2, layout(right) style(right)",
      'display "CUR2=" s(current)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "new")
  expect_true(grepl("c1", manual_tag(res, "COLLS")) && grepl("c2", manual_tag(res, "COLLS")))
  expect_manual_output_match(res, "21\\.2973")
  expect_manual_output_match(res, "3019\\.459")
  expect_equal(manual_tag(res, "CUR2"), "new2")
})
