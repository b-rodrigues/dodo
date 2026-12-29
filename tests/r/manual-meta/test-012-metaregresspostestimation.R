# Stata 19 Meta-Analysis Reference Manual — meta regress postestimation
# https://www.stata.com/manuals/metametaregresspostestimation.pdf
#
# Examples 1-3: estat bubbleplot, margins at(), predict reffects se() + qnorm.

test_that("meta regress postestimation examples 1-3: bubbleplot, margins, predict, qnorm", {
  res <- run_manual_example(
    c(
      'use "bcgset.dta", clear',
      "meta regress latitude_c",
      'display "EX1"',
      "estat bubbleplot",
      'graph export "bubble.svg", replace',
      'display "EX2"',
      "margins, at(latitude_c = (-18.5 -5.5 16.5))",
      'display "EX3"',
      "predict double u, reffects se(se_u)",
      "generate double ustandard = u/se_u",
      'label variable ustandard "Standardized predicted random effects"',
      "qnorm ustandard, mlabel(trial)",
      'graph export "qnorm_u.svg", replace',
      "summarize u se_u",
      "predict double xb, xb",
      "predict double stdp, stdp",
      "predict double fit, fitted",
      "predict double resid, residuals",
      "predict double h, hat",
      "predict double se_comp, reses",
      "predict double u_sub if latitude_c < 0, reffects",
      "egen double hsum = total(h)",
      'display "HSUM=" hsum[1]',
      'display "SUB_N=" (u_sub[1] < .)',
      "list trial u se_u se_comp xb stdp fit resid h in 1/3"
    ),
    data = "bcgset"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_plot_saved(res, "bubble.svg")
  expect_manual_plot_saved(res, "qnorm_u.svg")

  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_row_approx(e2, "^\\s*1\\s+", c(-0.1839386, 0.1586092, -1.16, 0.246, -0.4948069, 0.1269297), tol = 1e-3)
  expect_manual_row_approx(e2, "^\\s*2\\s+", c(-0.562261, 0.1091839, -5.15, 0.000, -0.7762574, -0.3482645), tol = 1e-3)
  expect_manual_row_approx(e2, "^\\s*3\\s+", c(-1.202499, 0.1714274, -7.01, 0.000, -1.53849, -0.8665072), tol = 1e-3)

  expect_manual_num_approx(res, "HSUM", 2.0, tol = 1e-4)
  # Check diagnostic SE < comparative SE and finite u, h in row 1
  e3 <- manual_section(res, "EX3")
  expect_manual_output_match(e3, "1\\.\\s+1\\s+")
  r1_line <- grep("^\\s*1\\.\\s+", e3$lines, value = TRUE)[1]
  r1_nums <- as.numeric(regmatches(r1_line, gregexpr("-?\\d+\\.\\d+", r1_line))[[1]])
  # columns: u, se_u (diag), se_comp (comp), xb, stdp, fit, resid, h
  expect_true(r1_nums[2] > 0 && r1_nums[3] > r1_nums[2], info = r1_line)
  expect_equal(r1_nums[6], r1_nums[4] + r1_nums[1], tolerance = 1e-4)
  expect_true(r1_nums[8] > 0 && r1_nums[8] < 1)
})
