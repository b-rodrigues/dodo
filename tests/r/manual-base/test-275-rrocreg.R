# Stata 19 Base Reference Manual — rocreg
# https://www.stata.com/manuals/rrocreg.pdf
#
#   use "hanley.dta", clear
#   list disease rating in 1/9
#   roctab disease rating, graph aspectratio(1) name(a) nodraw title("roctab")
#   quietly rocreg disease rating
#   rocregplot, name(b) nodraw legend(off) title("rocreg")
#   graph combine a b
#   roctab disease rating, summary
#   rocreg disease rating, tiecorrected bseed(29092)

test_that("rocreg: manual example output", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "list disease rating in 1/9",
      'roctab disease rating, graph aspectratio(1) name(a) nodraw title("roctab")',
      "quietly rocreg disease rating",
      'rocregplot, name(b) nodraw legend(off) title("rocreg")',
      "graph combine a b",
      "roctab disease rating, summary",
      "rocreg disease rating, tiecorrected bseed(29092)"
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0307\\s+0\\.83295\\s+0\\.95339")
  expect_manual_output_match(res, "Bootstrap\\s+results\\s+Number\\s+of\\s+obs\\s+=\\s+109")
  expect_manual_output_match(res, "Replications\\s+=\\s+1,000")
  expect_manual_output_match(res, "Nonparametric\\s+ROC\\s+estimation")
  expect_manual_output_match(res, "Control\\s+standardization:\\s+empirical,\\s+corrected\\s+for\\s+ties")
  expect_manual_output_match(res, "\\.8931711\\s+\\.0010376\\s+\\.0309808\\s+\\.8324498\\s+\\.9538923")
})
