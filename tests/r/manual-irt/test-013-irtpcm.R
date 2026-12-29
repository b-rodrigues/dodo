# Stata 19 Item Response Theory Reference Manual — irt pcm
# https://www.stata.com/manuals/irtirtpcm.pdf
#
# Example 1: Fitting a PCM on alike.dta (v1-v8, categories 0, 1, 2) plus GPCM check.

test_that("IRT manual 013 irt pcm: example 1 matches manual output and stored results", {
  res <- run_manual_example(
    c(
      'use "alike.dta", clear',
      "list in 1/5, nolabel",
      "irt pcm v1-v8",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_MODEL1=" e(model1)',
      'display "E_K_OUT1=" %16.12g e(k_out1)',
      "irtgraph icc v4, xlabel(-4 -.33 .71 4)",
      'graph export "ex1_ccc_v4.svg", replace',
      "irtgraph icc v2, xlabel(-4 -.51 -1.59 4)",
      'graph export "ex1_ccc_v2.svg", replace',
      "irt gpcm v1-v8",
      'display "E_LL_GPCM=" %16.12g e(ll)',
      'display "E_MODEL1_GPCM=" e(model1)'
    ),
    data = "alike"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Partial credit model\\s+Number of obs\\s*=\\s*2,941")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-19678\\.271")
  expect_manual_num_approx(res, "E_N", 2941, tol = 0)
  expect_manual_num_approx(res, "E_LL", -19678.271, tol = 5e-3)
  expect_manual_num_approx(res, "E_K_OUT1", 3, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "pcm")
  expect_equal(manual_tag(res, "E_MODEL1_GPCM"), "gpcm")
  # GPCM generalizes PCM so its LL must be >= PCM LL
  expect_true(manual_num(res, "E_LL_GPCM") >= -19678.271)

  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.8375472, 0.0194059, 43.16, 0.000, 0.7995124, 0.875582), tol = 1e-3, label = "Discrim")
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(-1.546962, 0.1128848, -13.70, 0.000), tol = 3e-3, label = "v1:1v0")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(-2.463391, 0.0900475, -27.36, 0.000), tol = 3e-3, label = "v1:2v1")
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(-0.508318, 0.0803871, -6.32, 0.000), tol = 2e-3, label = "v2:1v0")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(-1.592003, 0.0753361, -21.13, 0.000), tol = 3e-3, label = "v2:2v1")
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(-0.3337874, 0.0580143, -5.75, 0.000), tol = 2e-3, label = "v4:1v0")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(0.7146057, 0.0614175, 11.64, 0.000), tol = 2e-3, label = "v4:2v1")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(3.115386, 0.1146119, 27.18, 0.000), tol = 4e-3, label = "v6:2v1")
  expect_manual_row_approx(res, "^\\s*1 vs 0\\s+", c(1.514291, 0.0685158, 22.10, 0.000), tol = 3e-3, label = "v8:1v0")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(1.63067, 0.0933511, 17.47, 0.000), tol = 3e-3, label = "v8:2v1")

  expect_manual_plot_saved(res, "ex1_ccc_v4.svg")
  expect_manual_plot_saved(res, "ex1_ccc_v2.svg")
  expect_manual_plots_distinct(res, c("ex1_ccc_v4.svg", "ex1_ccc_v2.svg"))
})
