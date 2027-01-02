# Stata 19 Multivariate Statistics Reference Manual — mvmdspostestimationplots
# https://www.stata.com/manuals/mvmdspostestimationplots.pdf
# Commands extracted faithfully from the manual examples (6 commands).

test_that("MV manual mvmdspostestimationplots: examples", {
  res <- run_manual_example(
    c(
      "use \"morse_long.dta\"",
      "generate sim = freqsame/100",
      "mdslong sim, id(digit1 digit2) s2d(standard) noplot",
      "mdsconfig, title(Morse code digit dissimilarity) subtitle(Data: Rothkopf 1957) saving(\"mdsconfig.svg\", replace)",
      "mdsshepard, saving(\"mdsshepard.svg\", replace)",
      "mdsshepard, separate"
    ),
    data = c("morse_long")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "mdsconfig.svg")
  expect_manual_plot_saved(res, "mdsshepard.svg")
  expect_manual_plots_distinct(res, c("mdsconfig.svg", "mdsshepard.svg"))
})

