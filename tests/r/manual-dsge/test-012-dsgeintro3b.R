# Stata 19 DSGE Reference Manual — Intro 3b: New Classical model
# https://www.stata.com/manuals/dsgeintro3b.pdf

test_that("DSGE manual 012 Intro 3b: 9-equation New Classical RBC solve and IRF comparison", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "PERS_BEGIN"',
      "dsge (c = F.c - (1-{beta}+{beta}*{delta})*F.r, unobserved) ///",
      "     ({eta}*h = w - c, unobserved) ///",
      "     ({phi1}*x = y - {phi2}*c - g, unobserved) ///",
      "     (y = (1-{alpha})*(z+h) + {alpha}*k) ///",
      "     (w = y - h, unobserved) ///",
      "     (r = y - k, unobserved) ///",
      "     (F.k = {delta}*x+ (1-{delta})*k, state noshock) ///",
      "     (F.z = {rhoz}*z, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(beta=0.96 eta=1 alpha=0.3 delta=0.025 phi1=0.2 phi2=0.6 rhoz=0.8 rhog=0.3) ///",
      "     solve noidencheck",
      'display "PERS_LL=" %16.10g e(ll)',
      'display "TRANS_BEGIN"',
      "estat transition",
      "irf set rbcirf",
      "irf create persistent",
      "irf graph irf, irf(persistent) impulse(z) response(y c x h w z) noci byopts(yrescale)",
      'graph export "intro3b_pers.svg", replace',
      'display "TRAN_BEGIN"',
      "dsge (c = F.c - (1-{beta}+{beta}*{delta})*F.r, unobserved) ///",
      "     ({eta}*h = w - c, unobserved) ///",
      "     ({phi1}*x = y - {phi2}*c - g, unobserved) ///",
      "     (y = (1-{alpha})*(z+h) + {alpha}*k) ///",
      "     (w = y - h, unobserved) ///",
      "     (r = y - k, unobserved) ///",
      "     (F.k = {delta}*x+ (1-{delta})*k, state noshock) ///",
      "     (F.z = {rhoz}*z, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(beta=0.96 eta=1 alpha=0.3 delta=0.025 phi1=0.2 phi2=0.6 rhoz=0.6 rhog=0.3) ///",
      "     solve noidencheck",
      'display "TRAN_LL=" %16.10g e(ll)',
      "irf create transitory, replace",
      "irf graph irf, irf(transitory) impulse(z) response(y c x h w z) noci byopts(yrescale)",
      'graph export "intro3b_tran.svg", replace',
      "irf ograph (persistent z c irf) (transitory z c irf)",
      'graph export "intro3b_ograph.svg", replace'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PERS_LL", -1957.0261, tol = 1e-2)
  expect_manual_output_match(res, "Note:\\s+Skipped identification check\\.")
  expect_manual_output_match(res, "Note:\\s+Model solved at specified parameters\\.")

  tr <- manual_section(res, "TRANS_BEGIN", "TRAN_BEGIN")
  expect_manual_row_approx(tr, "^\\s*k\\s+", 0.9256785, tol = 1e-4)
  expect_manual_row_approx(tr, "^\\s*z\\s+", 0.1078282, tol = 1e-4)
  expect_manual_row_approx(tr, "^\\s*g\\s+", -0.1070547, tol = 1e-4)
  expect_manual_row_approx(tr, "^\\s*z\\s+", 0.8, tol = 1e-4)
  expect_manual_row_approx(tr, "^\\s*g\\s+", 0.3, tol = 1e-4)

  expect_manual_num_approx(res, "TRAN_LL", -1659.7331, tol = 1e-2)
  expect_manual_output_match(res, "file rbcirf\\.irf created")
  expect_manual_output_match(res, "file rbcirf\\.irf now active")
  expect_manual_output_match(res, "file rbcirf\\.irf updated")
  expect_manual_plot_saved(res, "intro3b_pers.svg")
  expect_manual_plot_saved(res, "intro3b_tran.svg")
  expect_manual_plot_saved(res, "intro3b_ograph.svg")
  expect_manual_plots_distinct(res, c("intro3b_pers.svg", "intro3b_tran.svg", "intro3b_ograph.svg"))
})
