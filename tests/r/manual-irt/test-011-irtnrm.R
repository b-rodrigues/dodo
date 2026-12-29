# Stata 19 Item Response Theory Reference Manual — irt nrm
# https://www.stata.com/manuals/irtirtnrm.pdf
#
# Example 1: Fitting an NRM on science.dta (q1-q4, categories 1..4).

test_that("IRT manual 011 irt nrm: example 1 matches manual output and stored results", {
  res <- run_manual_example(
    c(
      'use "science.dta", clear',
      "irt nrm q1-q4",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_K_OUT1=" %16.12g e(k_out1)',
      'display "E_MODEL1=" e(model1)',
      "matrix list e(out1)",
      "irtgraph icc q1, xlabel(-4 -1.35 -.85 -.56 4, alt)",
      'graph export "ex1_ccc_q1.svg", replace'
    ),
    data = "science"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Nominal response model\\s+Number of obs\\s*=\\s*1,799")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-9152\\.244")
  expect_manual_num_approx(res, "E_N", 1799, tol = 0)
  expect_manual_num_approx(res, "E_LL", -9152.244, tol = 3e-3)
  expect_manual_num_approx(res, "E_K_OUT1", 4, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "nrm")

  # Verify sign orientation and exact estimates scoped to each item header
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
  s_q1 <- item_section(res, "q1", "q2")
  s_q2 <- item_section(res, "q2", "q3")
  s_q3 <- item_section(res, "q3", "q4")
  s_q4 <- item_section(res, "q4")

  sub_section <- function(res_obj, hdr, next_hdr = NULL) {
    start <- grep(paste0("^\\s*", hdr, "\\s*$"), res_obj$lines)[[1]] + 1L
    if (is.null(next_hdr)) {
      end <- length(res_obj$lines)
    } else {
      end_hits <- grep(paste0("^\\s*", next_hdr, "\\s*$"), res_obj$lines)
      end <- end_hits[end_hits > start][[1]] - 1L
    }
    out <- res_obj
    out$lines <- res_obj$lines[start:end]
    out$output <- paste(out$lines, collapse = "\n")
    out
  }

  q1_d <- sub_section(s_q1, "Discrim", "Diff")
  q1_b <- sub_section(s_q1, "Diff")
  expect_manual_row_approx(q1_d, "^\\s*2 vs 1\\s+", c(0.4349366, 0.1221761, 3.56, 0.000, 0.1954759, 0.6743973), tol = 3e-3, label = "q1:a2")
  expect_manual_row_approx(q1_d, "^\\s*3 vs 1\\s+", c(-0.5492982, 0.1630795, -3.37, 0.001, -0.8689282, -0.2296683), tol = 3e-3, label = "q1:a3")
  expect_manual_row_approx(q1_d, "^\\s*4 vs 1\\s+", c(-0.5967016, 0.1459728, -4.09, 0.000, -0.882803, -0.3106002), tol = 3e-3, label = "q1:a4")
  expect_manual_row_approx(q1_b, "^\\s*2 vs 1\\s+", c(-0.8531528, 0.3228014, -2.64, 0.008, -1.485832, -0.2204737), tol = 5e-3, label = "q1:b2")
  expect_manual_row_approx(q1_b, "^\\s*3 vs 1\\s+", c(-1.346445, 0.3511587, -3.83, 0.000, -2.034703, -0.6581867), tol = 5e-3, label = "q1:b3")
  expect_manual_row_approx(q1_b, "^\\s*4 vs 1\\s+", c(-0.5634533, 0.1473554, -3.82, 0.000, -0.8522645, -0.2746422), tol = 4e-3, label = "q1:b4")

  expect_manual_row_approx(sub_section(s_q2, "Discrim", "Diff"), "^\\s*3 vs 1\\s+", c(0.6076979, 0.2000752, 3.04, 0.002), tol = 4e-3, label = "q2:a3")
  expect_manual_row_approx(sub_section(s_q3, "Discrim", "Diff"), "^\\s*4 vs 1\\s+", c(1.272605, 0.2287827, 5.56, 0.000), tol = 5e-3, label = "q3:a4")

  q4_d <- sub_section(s_q4, "Discrim", "Diff")
  q4_b <- sub_section(s_q4, "Diff")
  expect_manual_row_approx(q4_d, "^\\s*2 vs 1\\s+", c(0.9090316, 0.1734278, 5.24, 0.000, 0.5691194, 1.248944), tol = 4e-3, label = "q4:a2")
  expect_manual_row_approx(q4_d, "^\\s*3 vs 1\\s+", c(0.6275533, 0.1588602, 3.95, 0.000, 0.3161931, 0.9389136), tol = 4e-3, label = "q4:a3")
  expect_manual_row_approx(q4_d, "^\\s*4 vs 1\\s+", c(1.387606, 0.2034136, 6.82, 0.000, 0.9889224, 1.786289), tol = 5e-3, label = "q4:a4")
  expect_manual_row_approx(q4_b, "^\\s*2 vs 1\\s+", c(-0.9150171, 0.1377816, -6.64, 0.000), tol = 4e-3, label = "q4:b2")
  expect_manual_row_approx(q4_b, "^\\s*3 vs 1\\s+", c(-1.445922, 0.269392, -5.37, 0.000), tol = 5e-3, label = "q4:b3")
  expect_manual_row_approx(q4_b, "^\\s*4 vs 1\\s+", c(-0.4153831, 0.0870474, -4.77, 0.000), tol = 4e-3, label = "q4:b4")

  expect_manual_plot_saved(res, "ex1_ccc_q1.svg")
})
