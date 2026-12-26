# Stata 19 Base Reference Manual — loneway
# https://www.stata.com/manuals/rloneway.pdf
#
# Example 1:
#   use "auto7.dta"
#   loneway mpg manufacturer_grp if nummake == 4

test_that("loneway: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto7.dta", clear',
      "loneway mpg manufacturer_grp if nummake == 4"
    ),
    data = c("auto7")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-way analysis of variance for mpg")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+36")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.5228")
  expect_manual_output_match(res, "Between manufactur~p\\s+621\\.88889\\s+8\\s+77\\.736111\\s+3\\.70\\s+0\\.0049")
  expect_manual_output_match(res, "Within manufactur~p\\s+567\\.75\\s+27\\s+21\\.027778")
  expect_manual_output_match(res, "Total\\s+1189\\.6389\\s+35\\s+33\\.989683")
  expect_manual_output_match(res, "0\\.40270\\s+0\\.18770\\s+0\\.03481\\s+0\\.77060")
  expect_manual_output_match(res, "Estimated SD of manufactur~p effect\\s+3\\.765247")
  expect_manual_output_match(res, "Estimated SD within manufactur~p\\s+4\\.585605")
  expect_manual_output_match(res, "Est\\. reliability of a manufactur~p mean\\s+0\\.72950")
  expect_manual_output_match(res, "\\(evaluated at n=4\\.00\\)")
})
