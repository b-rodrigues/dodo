# Stata 19 Item Response Theory Reference Manual — irtgraph tif
# https://www.stata.com/manuals/irtirtgraphtif.pdf
#
# Example 1: TIF for binary items (masc1.dta, 2PL): irtgraph tif, se
# Formula: I(theta) = 1/sigma_theta^2 + sum_i I_i(theta), se(theta) = 1/sqrt(I(theta))

test_that("IRT manual 027 irtgraph tif: example 1 TIF and SE curve include prior term", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      'irtgraph tif, data("tif_data.dta", replace)',
      'graph export "ex1_tif.svg", replace',
      'irtgraph tif, se data("tif_se_data.dta", replace)',
      'graph export "ex1_tif_se.svg", replace'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_plot_saved(res, "ex1_tif.svg")
  expect_manual_plot_saved(res, "ex1_tif_se.svg")
  expect_manual_plots_distinct(res, c("ex1_tif.svg", "ex1_tif_se.svg"))

  d <- haven::read_dta(file.path(res$workdir, "tif_se_data.dta"))
  expect_equal(nrow(d), 300L)
  expect_true(ncol(d) >= 3L)
  # Includes prior precision 1/sigma^2 = 1.0, so min TIF >= 1.0 and max SE <= 1.0
  tif_vals <- d[[2]]
  se_vals <- d[[3]]
  expect_true(min(tif_vals) >= 1.0 - 1e-6)
  expect_true(max(se_vals) <= 1.0 + 1e-6)
  expect_equal(se_vals, 1 / sqrt(tif_vals), tolerance = 1e-6)
})
