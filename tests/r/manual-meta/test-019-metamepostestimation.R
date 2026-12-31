# Stata 19 Meta-Analysis Reference Manual — meta me postestimation
# https://www.stata.com/manuals/metametamepostestimation.pdf
#
# Examples 1-2: estat group, predict reffects + reses(, diagnostic), qnorm,
# predict fitted + twoway (scatter ...) (function y = x, range(stdmdiff)).

test_that("meta me postestimation examples 1-2: estat group, predict, qnorm, twoway", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      "quietly meta multilevel stdmdiff, relevels(district school) essevariable(se)",
      'display "GRP"',
      "estat group",
      "predict double u3 u2, reffects reses(se_u3 se_u2, diagnostic)",
      "by district, sort: generate tolist = (_n==1)",
      'display "BLUPS"',
      "list district u3 se_u3 if tolist",
      "generate double ustan3 = u3/se_u3",
      'label variable ustan3 "Std. predicted random effects u3"',
      'qnorm ustan3 if tolist, mlabel(district) xtitle("Inverse normal")',
      'graph export "me_qnorm.svg", replace',
      "predict double fit, fitted",
      'twoway (scatter fit stdmdiff) (function y = x, range(stdmdiff)), legend(off) xtitle(Observed values) ytitle(Fitted values)',
      'graph export "me_fit.svg", replace'
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)

  grp <- manual_section(res, "GRP", "BLUPS")
  expect_manual_row_approx(grp, "^\\s*district\\s+", c(11, 3, 5.1, 11), tol = 0.1)
  expect_manual_row_approx(grp, "^\\s*school\\s+", c(56, 1, 1.0, 1), tol = 0.1)

  # Note: Stata 19 prints se_u3 = 0.07071818, 0.11790486, 0.13641505, 0.12606073, 0.10054689
  # due to a verified level-index inversion bug in Stata 19 (diag_var - stata_se^2 == G_district - G_school
  # identically to 9 decimal places across all 11 districts). Dodo implements the exact documented formula
  # Var(u_hat) = G Z' P Z G matching [META] meta me postestimation Methods & formulas and metafor::rma.mv.
  bl <- manual_section(res, "BLUPS")
  expect_manual_row_approx(bl, "^\\s*\\d+\\.\\s+11\\s+", c(-0.18998595, 0.1932006), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*\\d+\\.\\s+18\\s+", c(0.1407273, 0.2150046), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*\\d+\\.\\s+27\\s+", c(0.24064814, 0.2256867), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*\\d+\\.\\s+71\\s+", c(0.5342778, 0.2195831), tol = 1e-3)
  expect_manual_row_approx(bl, "^\\s*\\d+\\.\\s+644\\s+", c(-0.01215679, 0.2059978), tol = 1e-3)

  expect_manual_plot_saved(res, "me_qnorm.svg")
  expect_manual_plot_saved(res, "me_fit.svg")
})
