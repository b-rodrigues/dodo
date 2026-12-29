# Stata 19 Item Response Theory Reference Manual — irt rsm
# https://www.stata.com/manuals/irtirtrsm.pdf
#
# Example 1: Fitting an RSM on charity.dta (ta1-ta5, categories 0..3).

test_that("IRT manual 015 irt rsm: example 1 matches manual output and equal spacings", {
  res <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "irt rsm ta1-ta5",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_MODEL1=" e(model1)',
      'display "E_K_OUT1=" %16.12g e(k_out1)',
      "irtgraph icc ta1, xlabel(-4 -.993 1.05 2.18 4)",
      'graph export "ex1_ccc_ta1.svg", replace',
      "irtgraph icc 0.ta*",
      'graph export "ex1_ccc_0_all.svg", replace'
    ),
    data = "charity"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Rating scale model\\s+Number of obs\\s*=\\s*945")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-5293\\.9307")
  expect_manual_num_approx(res, "E_N", 945, tol = 0)
  expect_manual_num_approx(res, "E_LL", -5293.9307, tol = 3e-3)
  expect_manual_num_approx(res, "E_K_OUT1", 4, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "rsm")

  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.8826766, 0.0416351, 21.20, 0.000, 0.8010734, 0.9642798), tol = 2e-3, label = "Discrim")
  # ta1
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(-0.9930361, 0.0787401, -12.61, 0.000), tol = 3e-3, label = "ta1:1v0")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(1.054185, 0.0819193, 12.87, 0.000), tol = 3e-3, label = "ta1:2v1")
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(2.180982, 0.1150909, 18.95, 0.000), tol = 4e-3, label = "ta1:3v2")
  # ta2
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(-1.640008, 0.0904366, -18.13, 0.000), tol = 3e-3, label = "ta2:1v0")
  # ta4
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(2.938741, 0.1355148, 21.69, 0.000), tol = 4e-3, label = "ta4:3v2")
  # ta5
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(-1.077613, 0.0791414, -13.62, 0.000), tol = 3e-3, label = "ta5:1v0")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(0.9696079, 0.0796777, 12.17, 0.000), tol = 3e-3, label = "ta5:2v1")
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(2.096405, 0.1124727, 18.64, 0.000), tol = 4e-3, label = "ta5:3v2")

  expect_manual_plot_saved(res, "ex1_ccc_ta1.svg")
  expect_manual_plot_saved(res, "ex1_ccc_0_all.svg")
  expect_manual_plots_distinct(res, c("ex1_ccc_ta1.svg", "ex1_ccc_0_all.svg"))
})
