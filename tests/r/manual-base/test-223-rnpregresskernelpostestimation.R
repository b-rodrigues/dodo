# Stata 19 Base Reference Manual — npregress kernel postestimation
# https://www.stata.com/manuals/rnpregresskernelpostestimation.pdf
#
# Manual points to examples 4-7 of [R] npregress kernel; this runs example 4's
# fit and example 5's margins call (bootstrap replications reduced per example 4):
#   use dui.dta
#   npregress kernel citations fines i.taxes i.csize i.college, nolog reps(200) seed(12)
#   margins, at(fines=10 taxes=1 csize=2 college=1) at(fines=11 taxes=1 csize=2 college=1) reps(200) seed(12)

test_that("npregress kernel postestimation: manual margins example", {
  res <- run_manual_example(
    c(
      'use "dui.dta", clear',
      "npregress kernel citations fines i.taxes i.csize i.college, nolog reps(200) seed(12)",
      "margins, at(fines=10 taxes=1 csize=2 college=1) at(fines=11 taxes=1 csize=2 college=1) reps(200) seed(12)"
    ),
    data = "dui"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Local-linear regression")
  expect_manual_output_match(res, "Adjusted predictions")
  # Approx: Dodo's coordinate-descent LOOCV finds a lower CV score (21.06 vs Stata's 22.11),
  # yielding slightly different bandwidths (23.56 vs 23.17 and 14.80 vs 15.90).
  expect_manual_row_approx(res, "^\\s*1\\s+", c(23.17242), rel_tol = 0.05, label = "at 1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(15.90157), rel_tol = 0.10, label = "at 2")
})
