# Stata 19 Base Reference Manual — lroc
# https://www.stata.com/manuals/rlroc.pdf
#
# Example 1:
#   use "heart.dta"
#   logistic death i.site i.hcabg i.killip i.age
#   lroc

test_that("lroc: manual example output", {
  res <- run_manual_example(
    c(
      'use "heart.dta", clear',
      "logistic death i.site i.hcabg i.killip i.age",
      "lroc"
    ),
    data = c("heart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic model for death")
  expect_manual_output_match(res, "Number\\s+of\\s+observations\\s+=\\s+4483")
  expect_manual_output_match(res, "Area\\s+under\\s+ROC\\s+curve\\s+=\\s+0\\.7965")
})
