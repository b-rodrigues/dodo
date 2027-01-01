# Stata 19 Multilevel Mixed-Effects Reference Manual — meglm postestimation
# https://www.stata.com/manuals/memeglmpostestimation.pdf
#
# Worked examples:
# - Example 1: Random effects & ebmodes (bangladesh.dta)
# - Example 2: Predicted probabilities & classification table (bangladesh.dta)
# - Example 3: Anscombe residual diagnostics plot (bangladesh.dta)
# - Example 4: Ranking schools with predicted random effects (tvsfpors.dta)

test_that("ME manual 011 meglm postestimation: Examples 1, 2, and 3 bangladesh.dta match manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'display "FIT_BEGIN"',
      'meglm c_use ibn.urban age i.children, nocons nolog || district: ibn.urban, nocons family(bernoulli) link(logit) nofvlabel',
      'predict re_rural re_urban, reffects reses(se_rural se_urban)',
      'by district, sort: generate tag = (_n==1)',
      'display "RE_BEGIN"',
      'list district re_rural se_rural re_urban se_urban if district <= 10 & tag, sep(0)',
      'predict mod_rural mod_urban, reffects ebmodes',
      'display "MOD_BEGIN"',
      'list district re_rural mod_rural re_urban mod_urban if district <= 10 & tag, sep(0)',
      'predict pr, pr',
      'predict prm, pr conditional(ebmodes)',
      'display "PR_BEGIN"',
      'list c_use pr prm if district == 38',
      'generate p_use = pr > .5',
      'display "TAB_BEGIN"',
      'tab2 c_use p_use, row',
      'predict anscombe, anscombe',
      'generate n = _n',
      'twoway (scatter anscombe n if c_use) (scatter anscombe n if !c_use), yline(-2 2) legend(off)',
      'graph export "ex3_anscombe.svg", replace'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "RE_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects GLM\\s+Number of obs\\s*=\\s*1,934")
  expect_manual_output_match(fit, "Family:\\s+Bernoulli")
  expect_manual_output_match(fit, "Link:\\s+Logit")
  expect_manual_row_approx(fit, "Wald chi2\\(6\\)\\s*=", 120.59, tol = 0.5, label = "Wald")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -1199.3268, tol = 0.05, label = "ll")
  expect_manual_row_approx(fit, "var\\(0\\.urban\\)", c(0.3882825, 0.1284858), tol = 5e-3, label = "var 0.urban")
  expect_manual_row_approx(fit, "var\\(1\\.urban\\)", c(0.239777, 0.1403374), tol = 5e-3, label = "var 1.urban")

  re <- manual_section(res, "RE_BEGIN", "MOD_BEGIN")
  expect_manual_row_approx(re, "^\\s*1\\.\\s+", c(1, -0.9523374, 0.316291, -0.5619418, 0.2329456), tol = 5e-3, label = "d1")
  expect_manual_row_approx(re, "^\\s*140\\.\\s+", c(4, -0.2703357, 0.3980832, 0.574464, 0.3962131), tol = 5e-3, label = "d4")
  expect_manual_row_approx(re, "^\\s*352\\.\\s+", c(10, -0.5624707, 0.4763545, 0.0, 0.4896702), tol = 5e-3, label = "d10")

  md <- manual_section(res, "MOD_BEGIN", "PR_BEGIN")
  expect_manual_row_approx(md, "^\\s*1\\.\\s+", c(1, -0.9523374, -0.9295366, -0.5619418, -0.5584528), tol = 5e-3, label = "mod d1")
  expect_manual_row_approx(md, "^\\s*118\\.\\s+", c(2, -0.0425217, -0.0306312, 0.0, 0.0), tol = 5e-3, label = "mod d2")

  pr <- manual_section(res, "PR_BEGIN", "TAB_BEGIN")
  expect_manual_row_approx(pr, "^\\s*1228\\.\\s+Yes\\s+", c(0.5783408, 0.5780864), tol = 5e-3, label = "pr 1228")
  expect_manual_row_approx(pr, "^\\s*1241\\.\\s+No\\s+", c(0.1179788, 0.1203522), tol = 5e-3, label = "pr 1241")

  tb <- manual_section(res, "TAB_BEGIN")
  expect_manual_row_approx(tb, "^\\s*No\\s+", c(991, 184, 1175), tol = 1, label = "tab No")
  expect_manual_row_approx(tb, "^\\s*Yes\\s+", c(423, 336, 759), tol = 1, label = "tab Yes")
  expect_manual_row_approx(tb, "^\\s*Total\\s+", c(1414, 520, 1934), tol = 1, label = "tab Total")

  expect_manual_plot_saved(res, "ex3_anscombe.svg")
})

test_that("ME manual 011 meglm postestimation: Example 4 tvsfpors.dta school ranking matches manual", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      'display "FIT_BEGIN"',
      'meologit thk prethk i.cc##i.tv || school: || class:',
      'predict re_school re_class, reffects reses(se_school se_class)',
      'generate lower = re_school - 1.96*se_school',
      'generate upper = re_school + 1.96*se_school',
      'egen tag = tag(school)',
      'gsort +re_school -tag',
      'generate rank = sum(tag)',
      'generate labpos = re_school + 1.96*se_school + .1',
      'twoway (rcap lower upper rank) (scatter re_school rank) (scatter labpos rank, mlabel(school) msymbol(none) mlabpos(0)), xtitle(rank) ytitle(Predicted posterior mean) legend(off)',
      'graph export "ex4_rank.svg", replace'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)
  fit <- manual_section(res, "FIT_BEGIN")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -2114.5881, tol = 1e-2, label = "ll")
  expect_manual_plot_saved(res, "ex4_rank.svg")
})
