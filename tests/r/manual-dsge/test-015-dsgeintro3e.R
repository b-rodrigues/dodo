# Stata 19 DSGE Reference Manual — Intro 3e: Nonlinear New Classical model
# https://www.stata.com/manuals/dsgeintro3e.pdf

test_that("DSGE manual 015 Intro 3e: nonlinear RBC, steady, covariance, nlcom, graph combine", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+F.r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) constraint(1/4)",
      'display "EST_LL=" %16.10g e(ll)',
      'display "STEADY_BEGIN"',
      "estat steady",
      'display "COV_BEGIN"',
      "estat covariance",
      "estimates store dsgenl",
      "quietly estat covariance, post",
      'display "NLCOM_BEGIN"',
      "nlcom sqrt(_b[i:var(i)] / _b[y:var(y)])",
      "estimates restore dsgenl",
      'display "POL_BEGIN"',
      "estat policy",
      'display "TRANS_BEGIN"',
      "estat transition",
      "irf set rbcirf, replace",
      "irf create est, step(20) replace",
      "irf graph irf, impulse(z) response(y c i h w z) byopts(yrescale)",
      'graph export "intro3e_est.svg", replace',
      "dsgenl",
      "matrix b = e(b)",
      "matrix b[1,5] = 0.6",
      'display "ALT_BEGIN"',
      "dsgenl (1/c = {beta}*(1/F.c)*(1+F.r-{delta})) ///",
      "       ({chi}/(1-h) = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) ///",
      "       from(b) solve noidencheck",
      'display "ALT_LL=" %16.10g e(ll)',
      "irf create alt, step(20) replace",
      "irf ograph (est z y irf) (alt z y irf)",
      'graph export "intro3e_ograph.svg", replace',
      "foreach v in c h i w y z {",
      "  irf ograph (est z `v' irf) (alt z `v' irf), name(`v') nodraw",
      "}",
      "graph combine c h i w y z",
      'graph export "intro3e_combine.svg", replace'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EST_LL", -639.39684, tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(0.3133483, 0.0614696), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(2.287682, 0.1036018), tol = 1e-2)

  st <- manual_section(res, "STEADY_BEGIN", "COV_BEGIN")
  expect_manual_row_approx(st, "^\\s*k\\s+", 18.75991, tol = 1e-3)
  expect_manual_row_approx(st, "^\\s*z\\s+", 1, tol = 1e-4)
  expect_manual_row_approx(st, "^\\s*c\\s+", 1.526432, tol = 1e-3)
  expect_manual_row_approx(st, "^\\s*i\\s+", 0.4689977, tol = 1e-3)
  expect_manual_row_approx(st, "^\\s*r\\s+", 0.035101, tol = 1e-3)
  expect_manual_row_approx(st, "^\\s*w\\s+", 2.02027, tol = 1e-3)
  expect_manual_row_approx(st, "^\\s*h\\s+", 0.6617621, tol = 1e-3)
  expect_manual_row_approx(st, "^\\s*y\\s+", 1.99543, tol = 1e-3)

  cov <- manual_section(res, "COV_BEGIN", "NLCOM_BEGIN")
  expect_manual_row_approx(cov, "^\\s*var\\(c\\)\\s+", c(0.870567, 0.1701705), tol = 1e-2)
  expect_manual_row_approx(cov, "^\\s*var\\(i\\)\\s+", c(196.9607, 19.01966), tol = 0.5)
  expect_manual_row_approx(cov, "^\\s*var\\(y\\)\\s+", c(12.61211, 1.298179), tol = 0.05)

  nl <- manual_section(res, "NLCOM_BEGIN", "POL_BEGIN")
  expect_manual_row_approx(nl, "^\\s*_nl_1\\s+", c(3.951809, 0.0303923), tol = 1e-2)

  pol <- manual_section(res, "POL_BEGIN", "TRANS_BEGIN")
  expect_manual_row_approx(pol, "^\\s*k\\s+", 0.5530748, tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*z\\s+", c(0.1006471, 0.0040593), tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*k\\s+", 0.217624, tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*z\\s+", c(1.453057, 0.0020449), tol = 1e-2)

  tr <- manual_section(res, "TRANS_BEGIN", "ALT_BEGIN")
  expect_manual_row_approx(tr, "^\\s*k\\s+", 0.9531461, tol = 1e-3)
  expect_manual_row_approx(tr, "^\\s*z\\s+", c(0.1463676, 0.0005478), tol = 1e-3)
  expect_manual_row_approx(tr, "^\\s*z\\s+", c(0.3133483, 0.0614696), tol = 1e-3)

  expect_manual_num_approx(res, "ALT_LL", -653.63973, tol = 1e-2)
  expect_manual_plot_saved(res, "intro3e_est.svg")
  expect_manual_plot_saved(res, "intro3e_ograph.svg")
  expect_manual_plot_saved(res, "intro3e_combine.svg")
  expect_manual_plots_distinct(res, c("intro3e_est.svg", "intro3e_ograph.svg", "intro3e_combine.svg"))
})
