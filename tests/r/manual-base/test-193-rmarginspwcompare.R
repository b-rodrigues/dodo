# Stata 19 Base Reference Manual — marginspwcompare
# https://www.stata.com/manuals/rmarginspwcompare.pdf
#
#   use "nhanes2.dta"
#   logistic highbp region##c.bmi
#   margins region, pwcompare
#   margins region, pwcompare(group)
#   margins region, pwcompare(group) mcompare(bonferroni)

test_that("marginspwcompare: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2.dta\"",
      "logistic highbp region##c.bmi",
      "margins region, pwcompare",
      "margins region, pwcompare(group)",
      "margins region, pwcompare(group) mcompare(bonferroni)"
    )
    , data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Pairwise\\s+comparisons\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+10,351")
  expect_manual_output_match(res, "Pairwise\\s+comparisons\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+10,351")
})

