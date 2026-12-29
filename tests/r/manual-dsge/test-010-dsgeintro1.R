# Stata 19 DSGE Reference Manual — Intro 1: Introduction to DSGEs
# https://www.stata.com/manuals/dsgeintro1.pdf
#
# Full worked example on rates2.dta: data prep, nonlinear NK dsgenl, nlcom,
# linear NK dsge, nlcom, estat policy/transition, irf set/create/graph,
# estimates store, tsappend, forecast create/estimates/solve, tsline.

test_that("DSGE manual 010 Intro 1: rates2 nonlinear and linear NK with IRF and forecast", {
  res <- run_manual_example(
    c(
      'use "rates2.dta", clear',
      "tsset",
      "describe",
      "generate p = 400*(ln(gdpdef) - ln(L.gdpdef))",
      'label variable p "Inflation rate"',
      'display "NL_BEGIN"',
      "dsgenl (1 = {beta}*(x/F.x)*(1/g)*(r/F.p)) ///",
      "       (1/{phi} + (p-1) = {phi}*x + {beta}*(F.p-1)) ///",
      "       ({beta}*r = p^(1/{beta})*u) ///",
      "       (ln(F.u) = {rhou}*ln(u)) ///",
      "       (ln(F.g) = {rhog}*ln(g)), ///",
      "       exostate(u g) observed(p r) unobserved(x) nolog",
      'display "NL_LL=" %16.10g e(ll)',
      'display "NL_N=" e(N)',
      'display "NL_NLCOM_BEGIN"',
      "nlcom 1/_b[beta]",
      'display "LIN_BEGIN"',
      "dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "     (x   = F.x - (r - F.p - g), unobserved) ///",
      "     (r   = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state)",
      'display "LIN_LL=" %16.10g e(ll)',
      'display "LIN_N=" e(N)',
      'display "LIN_NLCOM_BEGIN"',
      "nlcom 1/_b[beta]",
      'display "POL_BEGIN"',
      "estat policy",
      'display "TRANS_BEGIN"',
      "estat transition",
      "irf set nkirf.irf",
      "irf create model1",
      "irf graph irf, impulse(u) response(x p r u) byopts(yrescale)",
      'graph export "intro1_irf.svg", replace',
      "estimates store dsge_est",
      "tsappend, add(12)",
      "forecast create dsgemodel",
      "forecast estimates dsge_est",
      "forecast solve, prefix(d1_) begin(tq(2017q1))",
      "tsline d1_p if tin(2010q1, 2021q1), tline(2017q1)",
      'graph export "intro1_d1.svg", replace',
      "forecast solve, prefix(d2_) begin(tq(2014q1))",
      "tsline p d2_p if tin(2010q1, 2021q1), tline(2014q1)",
      'graph export "intro1_d2.svg", replace'
    ),
    data = "rates2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Nonlinear NK dsgenl
  nl <- manual_section(res, "NL_BEGIN", "NL_NLCOM_BEGIN")
  expect_manual_output_match(nl, "First-order DSGE model")
  expect_manual_output_match(nl, "Sample:\\s+1954q3\\s+thru\\s+2016q4")
  expect_equal(manual_num(res, "NL_N"), 250)
  expect_manual_num_approx(res, "NL_LL", -768.09383, tol = 1e-2)
  expect_manual_row_approx(nl, "^\\s*beta\\s+", c(0.5112917, 0.075773), tol = 1e-3)
  expect_manual_row_approx(nl, "^\\s*phi\\s+", c(5.895233, 1.652618), tol = 0.05)
  expect_manual_row_approx(nl, "^\\s*rhou\\s+", c(0.6989186, 0.0449146), tol = 1e-3)
  expect_manual_row_approx(nl, "^\\s*rhog\\s+", c(0.9556408, 0.0181346), tol = 1e-3)
  expect_manual_row_approx(nl, "^\\s*sd\\(e\\.u\\)\\s+", c(2.317573, 0.2987328), tol = 1e-2)
  expect_manual_row_approx(nl, "^\\s*sd\\(e\\.g\\)\\s+", c(0.6147308, 0.0973072), tol = 1e-2)

  nlnl <- manual_section(res, "NL_NLCOM_BEGIN", "LIN_BEGIN")
  expect_manual_row_approx(nlnl, "^\\s*_nl_1\\s+", c(1.955831, 0.2898524), tol = 1e-2)

  # Linear NK dsge
  lin <- manual_section(res, "LIN_BEGIN", "LIN_NLCOM_BEGIN")
  expect_manual_output_match(lin, "DSGE model")
  expect_manual_output_match(lin, "Sample:\\s+1954q3\\s+thru\\s+2016q4")
  expect_equal(manual_num(res, "LIN_N"), 250)
  expect_manual_num_approx(res, "LIN_LL", -768.09383, tol = 1e-2)
  expect_manual_row_approx(lin, "^\\s*beta\\s+", c(0.5112878, 0.0757909), tol = 1e-3)
  expect_manual_row_approx(lin, "^\\s*kappa\\s+", c(0.1696301, 0.0475493), tol = 1e-3)
  expect_manual_row_approx(lin, "^\\s*rhou\\s+", c(0.6989185, 0.0449192), tol = 1e-3)
  expect_manual_row_approx(lin, "^\\s*rhog\\s+", c(0.9556407, 0.0181342), tol = 1e-3)
  expect_manual_row_approx(lin, "^\\s*sd\\(e\\.u\\)\\s+", c(2.31759, 0.2988025), tol = 1e-2)
  expect_manual_row_approx(lin, "^\\s*sd\\(e\\.g\\)\\s+", c(0.614735, 0.0973277), tol = 1e-2)

  linnl <- manual_section(res, "LIN_NLCOM_BEGIN", "POL_BEGIN")
  expect_manual_row_approx(linnl, "^\\s*_nl_1\\s+", c(1.955846, 0.2899255), tol = 1e-2)

  pol <- manual_section(res, "POL_BEGIN", "TRANS_BEGIN")
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(-0.4170858, 0.0389324), tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(0.8818832, 0.2330568), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(-1.580149, 0.3926325), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(2.658658, 0.9045254), tol = 2e-2)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(0.1842446, 0.0567979), tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(1.724827, 0.2210255), tol = 5e-3)

  tr <- manual_section(res, "TRANS_BEGIN")
  expect_manual_row_approx(tr, "^\\s*u\\s+", c(0.6989185, 0.0449192), tol = 1e-3)
  expect_manual_row_approx(tr, "^\\s*g\\s+", c(0.9556407, 0.0181342), tol = 1e-3)

  expect_manual_output_match(res, "file nkirf\\.irf created")
  expect_manual_output_match(res, "file nkirf\\.irf now active")
  expect_manual_output_match(res, "file nkirf\\.irf updated")
  expect_manual_output_match(res, "Forecast model dsgemodel started\\.")
  expect_manual_output_match(res, "Added estimation results from dsge\\.")
  expect_manual_output_match(res, "Forecast model dsgemodel now contains 2 endogenous variables\\.")
  expect_manual_output_match(res, "Forecast 2 variables spanning 13 periods\\.")
  expect_manual_output_match(res, "Forecast 2 variables spanning 25 periods\\.")
  expect_manual_plot_saved(res, "intro1_irf.svg")
  expect_manual_plot_saved(res, "intro1_d1.svg")
  expect_manual_plot_saved(res, "intro1_d2.svg")
  expect_manual_plots_distinct(res, c("intro1_irf.svg", "intro1_d1.svg", "intro1_d2.svg"))
})
