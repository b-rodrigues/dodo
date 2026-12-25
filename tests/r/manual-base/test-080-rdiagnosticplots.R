# Stata 19 Base Reference Manual — Diagnostic plots
# https://www.stata.com/manuals/rdiagnosticplots.pdf
#
# symplot, quantile, qqplot, qnorm, pnorm, qchi, and pchi produce graphs only
# and store no non-graphical results to compare in a batch run.

test_that("Diagnostic plots: manual entry is graphical output only", {
  skip("Diagnostic plots are graph-only commands with no stored results to assert in batch.")
})
