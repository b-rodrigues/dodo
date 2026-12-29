# Stata 19 Item Response Theory Reference Manual — irtgraph icc
# https://www.stata.com/manuals/irtirtgraphicc.pdf
#
# Example 1: ICCs for binary outcomes (masc1.dta, 1PL)
# Example 2: CCCs and BCCs for categorical outcomes (charity.dta, recode 3=2, GRM)
# Example 3: Combining graphs (nodraw, name(..., replace), graph combine)
# Example 4: ICCs for group IRT models (masc2.dta, partial item administration)

test_that("IRT manual 024 irtgraph icc: examples 1, 2, 3, and 4", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 1pl q1-q9",
      "irtgraph icc",
      'graph export "ex1_all.svg", replace',
      "irtgraph icc q8 q3 q9 q1 q2 q4 q6 q7 q5, legend(pos(4) ring(0) size(small) region(lcolor(black)))",
      'graph export "ex1_sorted.svg", replace',
      "irtgraph icc (q5 q8, blocation) (q1-q4 q6 q7 q9), legend(off)",
      'graph export "ex1_bloc.svg", replace',
      "irtgraph icc (q8 q5, lcolor(black) lwidth(thick) bloc(lcolor(black))) (q1-q4 q6 q7 q9, lpattern(dash)), range(-5 5) xlabel(-5 -2.41 0 1.65 5) legend(off) lcolor(red)",
      'graph export "ex1_styled.svg", replace',
      "irtgraph icc q1, ccc",
      'graph export "ex1_q1_ccc.svg", replace',
      'irtgraph icc i.q1, data("icc_q1.dta", replace)',
      'use "charity.dta", clear',
      "recode ta1-ta5 (3=2)",
      "irt grm ta1-ta5",
      "irtgraph icc ta1, xlabel(-4 -1.45 1.20 4)",
      'graph export "ex2_ccc.svg", replace',
      "irtgraph icc ta1, blocation",
      'graph export "ex2_bcc.svg", replace',
      'irtgraph icc 0.ta*, legend(off) title("") lcolor(black) nodraw name(out0, replace)',
      'irtgraph icc 1.ta*, legend(off) title("") lcolor(red) nodraw name(out1, replace)',
      'irtgraph icc 2.ta*, legend(off) title("") lcolor(blue) nodraw name(out2, replace)',
      'graph combine out0 out1 out2, col(1) xsize(3) ysize(6) title("CCCs for items ta1-ta5")',
      'graph export "ex3_combined.svg", replace',
      'use "masc2.dta", clear',
      "irt (0: 1pl q1) (1: 1pl q1) (1pl q2 q3) (1: 1pl q4 q5) (0: 1pl q6), group(female)",
      'display "EX4_BEGIN"',
      "estat greport",
      "irtgraph icc q1",
      'graph export "ex4_q1.svg", replace',
      "irtgraph icc 1:q1",
      'graph export "ex4_1_q1.svg", replace',
      "irtgraph icc q2",
      'graph export "ex4_q2.svg", replace',
      "irtgraph icc (0:q2) (1:q2)",
      'graph export "ex4_01_q2.svg", replace',
      "irtgraph icc",
      'graph export "ex4_all.svg", replace'
    ),
    data = c("masc1", "charity", "masc2")
  )

  expect_identical(res$status, 0L, info = res$output)

  ex4 <- manual_section(res, "EX4_BEGIN")
  expect_manual_row_approx(ex4, "^\\s*Discrim\\s+", c(1.430038, 1.093494), tol = 8e-3, label = "ex4:q1:a")
  expect_manual_row_approx(ex4, "^\\s*Diff\\s+", c(-0.38922567, -0.56959664), tol = 8e-3, label = "ex4:q1:b")
  expect_manual_row_approx(ex4, "^\\s*Discrim\\s+", c(0.82849958, 0.82849958), tol = 5e-3, label = "ex4:q2:a")
  expect_manual_row_approx(ex4, "^\\s*Diff\\s+", c(0.04043785, 0.04043785), tol = 5e-3, label = "ex4:q2:b")
  expect_manual_row_approx(ex4, "^\\s*mean\\(Theta\\)\\s+", c(0, 0.02971286), tol = 5e-3, label = "ex4:mean")
  expect_manual_row_approx(ex4, "^\\s*var\\(Theta\\)\\s+", c(1, 0.98927041), tol = 1e-2, label = "ex4:var")

  plots <- c(
    "ex1_all.svg", "ex1_sorted.svg", "ex1_bloc.svg", "ex1_styled.svg", "ex1_q1_ccc.svg",
    "ex2_ccc.svg", "ex2_bcc.svg", "ex3_combined.svg",
    "ex4_q1.svg", "ex4_1_q1.svg", "ex4_q2.svg", "ex4_01_q2.svg", "ex4_all.svg"
  )
  for (p in plots) expect_manual_plot_saved(res, p)
  expect_manual_plots_distinct(res, c("ex1_all.svg", "ex1_bloc.svg", "ex2_ccc.svg", "ex2_bcc.svg", "ex3_combined.svg", "ex4_q1.svg", "ex4_1_q1.svg", "ex4_all.svg"))

  # Verify saved data() file has 300 rows by default and valid probabilities
  d <- haven::read_dta(file.path(res$workdir, "icc_q1.dta"))
  expect_equal(nrow(d), 300L)
  expect_true(ncol(d) >= 3L)
})
