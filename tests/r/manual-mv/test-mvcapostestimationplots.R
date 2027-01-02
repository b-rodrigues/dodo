# Stata 19 Multivariate Statistics Reference Manual — mvcapostestimationplots
# https://www.stata.com/manuals/mvcapostestimationplots.pdf
# Commands extracted faithfully from the manual examples (9 commands).

test_that("MV manual mvcapostestimationplots: examples", {
  res <- run_manual_example(
    c(
      "use \"ca_smoking.dta\"",
      "quietly ca rank smoking, norm(principal)",
      "cabiplot, nocolumn legend(on label(1 rank))",
      "cabiplot, norow legend(on label(1 smoking))",
      "cabiplot, xnegate norow legend(on label(1 smoking))",
      "quietly ca rank smoking, normalize(symmetric) dim(2)",
      "cabiplot, origin",
      "cabiplot, origin subtitle(\"Fictitious data, N = 193\") legend(pos(2) ring(0) col(1) lab(1 Employee rank) lab(2 Smoking status)) saving(\"cabiplot.svg\", replace)",
      "caprojection, saving(\"caproj.svg\", replace)"
    ),
    data = c("ca_smoking")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "cabiplot.svg")
  expect_manual_plot_saved(res, "caproj.svg")
  expect_manual_plots_distinct(res, c("cabiplot.svg", "caproj.svg"))
})

