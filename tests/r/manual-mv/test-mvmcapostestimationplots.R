# Stata 19 Multivariate Statistics Reference Manual — mvmcapostestimationplots
# https://www.stata.com/manuals/mvmcapostestimationplots.pdf
# Commands extracted faithfully from the manual examples (3 commands).

test_that("MV manual mvmcapostestimationplots: examples", {
  res <- run_manual_example(
    c(
      "use \"issp93.dta\"",
      "mca A-D, method(joint)",
      "mcaprojection, norm(principal) saving(\"mcaproj.svg\", replace)"
    ),
    data = c("issp93")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "mcaproj.svg")
})

