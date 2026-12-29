# Stata 19 Item Response Theory Reference Manual — irtgraph tcc
# https://www.stata.com/manuals/irtirtgraphtcc.pdf
#
# Example 1: TCC for binary items (masc1.dta, 2PL):
#   irtgraph tcc
#   irtgraph tcc, thetalines(-3/3) -> expected scores 1.02 1.95 3.35 4.92 6.27 7.26 7.92
#   irtgraph tcc, scorelines(2 4 6 7.5) -> theta -1.96 -.587 .777 2.31
# Plus NRM warning check and data() export.

test_that("IRT manual 025 irtgraph tcc: example 1 thetalines and scorelines", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      'irtgraph tcc, data("tcc_data.dta", replace)',
      'graph export "ex1_tcc.svg", replace',
      "irtgraph tcc, thetalines(-3/3)",
      'graph export "ex1_tcc_theta.svg", replace',
      'display "THETA_YVALS=" r(yvals)',
      "irtgraph tcc, scorelines(2 4 6 7.5)",
      'graph export "ex1_tcc_score.svg", replace',
      'display "SCORE_XVALS=" r(xvals)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)

  ty <- sort(manual_num_vec(res, "THETA_YVALS"))
  expect_equal(length(ty), 7L)
  expect_true(all(abs(ty - c(1.02, 1.95, 3.35, 4.92, 6.27, 7.26, 7.92)) <= 0.03),
              info = paste("Unexpected thetalines yvals:", paste(ty, collapse = " ")))

  sx <- sort(manual_num_vec(res, "SCORE_XVALS"))
  expect_equal(length(sx), 4L)
  expect_true(all(abs(sx - c(-1.96, -0.587, 0.777, 2.31)) <= 0.03),
              info = paste("Unexpected scorelines xvals:", paste(sx, collapse = " ")))

  plots <- c("ex1_tcc.svg", "ex1_tcc_theta.svg", "ex1_tcc_score.svg")
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, plots)

  d <- haven::read_dta(file.path(res$workdir, "tcc_data.dta"))
  expect_equal(nrow(d), 300L)
})

test_that("IRT manual 025 irtgraph tcc: nominal model emits warning note", {
  res <- run_manual_example(
    c(
      'use "science.dta", clear',
      "irt nrm q1-q4",
      "irtgraph tcc",
      'graph export "nrm_tcc.svg", replace'
    ),
    data = "science"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "nominal|ordinal")
  expect_manual_plot_saved(res, "nrm_tcc.svg")
})
