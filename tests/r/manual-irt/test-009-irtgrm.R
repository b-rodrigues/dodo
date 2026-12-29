# Stata 19 Item Response Theory Reference Manual — irt grm
# https://www.stata.com/manuals/irtirtgrm.pdf
#
# Example 1: Fitting a GRM on charity.dta (partial missing handling N=945,
#   listwise option, irtgraph icc BCC/CCC, irtgraph tcc).

test_that("IRT manual 009 irt grm: example 1 matches manual output and stored results", {
  res <- run_manual_example(
    c(
      'use "charity.dta", clear',
      "list in 1/5, nolabel",
      "irt grm ta1-ta5",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_K_CAT1=" %16.12g e(k_cat1)',
      'display "E_MODEL1=" e(model1)',
      "matrix list e(cat1)",
      "irtgraph icc ta1, blocation",
      'graph export "ex1_bcc_ta1.svg", replace',
      "irtgraph icc ta1, xlabel(-4 -1.35 1.55 2.9 4)",
      'graph export "ex1_ccc_ta1.svg", replace',
      "irtgraph tcc, thetalines(-1.96 0 1.96)",
      'graph export "ex1_tcc.svg", replace',
      'display "TCC_YVALS=" r(yvals)',
      "irt grm ta1-ta5, listwise",
      'display "E_N_LW=" %16.12g e(N)'
    ),
    data = "charity"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Graded response model\\s+Number of obs\\s*=\\s*945")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-5159\\.2791")
  expect_manual_num_approx(res, "E_N", 945, tol = 0)
  expect_manual_num_approx(res, "E_LL", -5159.2791, tol = 2e-3)
  expect_manual_num_approx(res, "E_K_CAT1", 4, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "grm")
  expect_true(manual_num(res, "E_N_LW") < 945 && manual_num(res, "E_N_LW") > 500)

  # Item discriminations and cutpoints scoped to each item header
  item_section <- function(res_obj, item, next_item = NULL) {
    start <- grep(paste0("^\\s*", item, "\\s*$"), res_obj$lines)[[1]] + 1L
    if (is.null(next_item)) {
      end <- length(res_obj$lines)
    } else {
      end_hits <- grep(paste0("^\\s*", next_item, "\\s*$"), res_obj$lines)
      end <- end_hits[end_hits > start][[1]] - 1L
    }
    out <- res_obj
    out$lines <- res_obj$lines[start:end]
    out$output <- paste(out$lines, collapse = "\n")
    out
  }
  s_ta1 <- item_section(res, "ta1", "ta2")
  s_ta4 <- item_section(res, "ta4", "ta5")
  s_ta5 <- item_section(res, "ta5")

  expect_manual_row_approx(s_ta1, "^\\s*Discrim\\s+", c(0.907542, 0.0955772, 9.50, 0.000, 0.7202142, 1.09487), tol = 3e-3, label = "ta1:a")
  expect_manual_row_approx(s_ta1, "^\\s*>=1\\s+", c(-1.540098, 0.1639425, -1.861419, -1.218776), tol = 4e-3, label = "ta1:>=1")
  expect_manual_row_approx(s_ta1, "^\\s*>=2\\s+", c(1.296135, 0.1427535, 1.016343, 1.575927), tol = 4e-3, label = "ta1:>=2")
  expect_manual_row_approx(s_ta1, "^\\s*=3\\s+", c(3.305059, 0.3248468, 2.668371, 3.941747), tol = 1e-2, label = "ta1:=3")

  expect_manual_row_approx(s_ta4, "^\\s*Discrim\\s+", c(1.93344, 0.1857629, 10.41, 0.000, 1.569351, 2.297528), tol = 5e-3, label = "ta4:a")
  expect_manual_row_approx(s_ta5, "^\\s*Discrim\\s+", c(1.42753, 0.1263962, 11.29, 0.000, 1.179798, 1.675262), tol = 4e-3, label = "ta5:a")
  expect_manual_row_approx(s_ta5, "^\\s*>=1\\s+", c(-0.8552358, 0.0833158, -1.018532, -0.6919399), tol = 3e-3, label = "ta5:>=1")
  expect_manual_row_approx(s_ta5, "^\\s*>=2\\s+", c(0.6805315, 0.07469, 0.5341418, 0.8269211), tol = 3e-3, label = "ta5:>=2")
  expect_manual_row_approx(s_ta5, "^\\s*=3\\s+", c(2.074243, 0.1538858, 1.772632, 2.375853), tol = 4e-3, label = "ta5:=3")

  tcc_y <- manual_num_vec(res, "TCC_YVALS")
  expect_equal(length(tcc_y), 3L)
  expect_true(all(abs(sort(tcc_y) - c(1.47, 5.35, 10.6)) <= 0.08))

  expect_manual_plot_saved(res, "ex1_bcc_ta1.svg")
  expect_manual_plot_saved(res, "ex1_ccc_ta1.svg")
  expect_manual_plot_saved(res, "ex1_tcc.svg")
})
