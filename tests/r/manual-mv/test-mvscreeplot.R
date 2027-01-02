# Stata 19 Multivariate Statistics Reference Manual — mvscreeplot
# https://www.stata.com/manuals/mvscreeplot.pdf
# Commands extracted faithfully from the manual examples (6 commands).

test_that("MV manual mvscreeplot: examples", {
  res <- run_manual_example(
    c(
      "use \"emd.dta\"",
      "pca ln_eat - hhsize",
      "screeplot, saving(\"screeplot.svg\", replace)",
      "scree, ci(asympt level(90) table)",
      "scree, ci(hetero reps(1000) seed(18228)) mean",
      "scree, ci(homo seed(56227))"
    ),
    data = c("emd")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "screeplot.svg")
})

