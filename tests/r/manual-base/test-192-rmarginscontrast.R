# Stata 19 Base Reference Manual — marginscontrast
# https://www.stata.com/manuals/rmarginscontrast.pdf
#
# Example 1:
#   use "margex.dta"
#   logistic outcome i.sex i.group
#   margins sex
#   margins r.sex
#   margins r.sex, contrast
#   margins sex group, contrast

test_that("marginscontrast: manual example output", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "logistic outcome i.sex i.group",
      "margins sex",
      "margins r.sex",
      "margins r.sex, contrast",
      "margins sex group, contrast"
    ),
    data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_output_match(res, "sex\\s+1\\s+16\\.61\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\)\\s+\\.0618291\\s+\\.0151719\\s+\\.0320927\\s+\\.0915656")
  expect_manual_output_match(res, "group\\s+2\\s+225\\.76\\s+0\\.0000")
})
