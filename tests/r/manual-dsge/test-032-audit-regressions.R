# Deep-audit regression & R oracle tests for Stata 19 DSGE suite

test_that("audit 1: multi-parameter linear constraints, stale _b[] isolation, nonlinear & inconsistent errors", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      # Fit unrelated regress so self.b_coefs contains stale values (including rhou/rhog absence)
      "regress p r",
      "constraint 1 _b[rhou] + _b[rhog] = 1.65",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), constraint(1) nolog",
      'display "SUM_CHK=" %16.10g (_b[rhou] + _b[rhog])',
      'display "SUM_LL=" %16.10g e(ll)',
      # RHS parameter reference with distinct eigenvalues (identified)
      "constraint 2 _b[rhou] = 0.8*_b[rhog]",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), constraint(2) nolog",
      'display "PROP_DIFF=" %16.10g (_b[rhou] - 0.8*_b[rhog])',
      'display "PROP_RHOU=" %16.10g _b[rhou]',
      # Equality constraint _b[rhou] = _b[rhog] paired with _b[beta] = 0.5 (4 free params, identified;
      # must NOT leak stale OLS _b[r] = 0.4359682)
      "constraint 3 _b[rhou] = _b[rhog]",
      "constraint 4 [structural]beta = 0.5",
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), constraints(3 4) nolog",
      'display "EQ_DIFF=" %16.10g (_b[rhou] - _b[rhog])',
      'display "EQ_RHOU=" %16.10g _b[rhou]',
      'display "B_STRUCT=" %16.10g _b[structural:beta]',
      "nlcom _b[structural:beta]*2",
      'display "NL_STRUCT=" %16.10g el(r(b),1,1)',
      # Nonlinear constraint rejected with r(198)
      "constraint 5 _b[rhou]*_b[rhog] = 0.5",
      "capture dsge (p = {beta}*F.p + {kappa}*x) ///",
      "             (x = F.x - (r - F.p - g), unobserved) ///",
      "             (r = (1/{beta})*p + u) ///",
      "             (F.u = {rhou}*u, state) ///",
      "             (F.g = {rhog}*g, state), constraint(5) nolog",
      'display "RC_NL=" _rc',
      # Inconsistent constraints rejected with r(412)
      "constraint 6 _b[rhou] = 0.3",
      "constraint 7 _b[rhou] = 0.5",
      "capture dsge (p = {beta}*F.p + {kappa}*x) ///",
      "             (x = F.x - (r - F.p - g), unobserved) ///",
      "             (r = (1/{beta})*p + u) ///",
      "             (F.u = {rhou}*u, state) ///",
      "             (F.g = {rhog}*g, state), constraint(6 7) nolog",
      'display "RC_INC=" _rc'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "SUM_CHK", 1.65, tol = 1e-8)
  expect_true(is.finite(manual_num(res, "SUM_LL")))
  expect_manual_num_approx(res, "PROP_DIFF", 0.0, tol = 1e-8)
  expect_true(manual_num(res, "PROP_RHOU") > 0.4 && manual_num(res, "PROP_RHOU") < 0.95)
  expect_manual_num_approx(res, "EQ_DIFF", 0.0, tol = 1e-8)
  expect_true(abs(manual_num(res, "EQ_RHOU") - 0.4359682) > 0.05)
  expect_manual_num_approx(res, "B_STRUCT", 0.5, tol = 1e-8)
  expect_manual_num_approx(res, "NL_STRUCT", 1.0, tol = 1e-8)
  expect_equal(manual_num(res, "RC_NL"), 198)
  expect_equal(manual_num(res, "RC_INC"), 412)
})

test_that("audit 2: decimal-scaled AR(1) DSGE matches stats::arima MLE, rank, and SEs", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y <- (as.numeric(df$y) - mean(as.numeric(df$y))) / 10000
  fit <- stats::arima(y, order = c(1, 0, 0), include.mean = FALSE, method = "ML")
  r_ll <- as.numeric(logLik(fit))
  r_rho <- unname(fit$coef["ar1"])
  r_sd <- sqrt(fit$sigma2)
  ar1_ll <- function(th) {
    rho <- th[1]; s <- th[2]; n <- length(y); v0 <- s^2 / (1 - rho^2)
    -0.5 * (log(2 * pi * v0) + y[1]^2 / v0) -
      0.5 * sum(log(2 * pi * s^2) + (y[-1] - rho * y[-n])^2 / s^2)
  }
  vce <- solve(-numDeriv::hessian(ar1_ll, c(r_rho, r_sd), method.args = list(d = 1e-5, r = 2)))
  r_se_rho <- sqrt(vce[1, 1])
  r_se_sd <- sqrt(vce[2, 2])

  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "generate ys = y / 10000",
      "dsge (ys = z) (F.z = {rho}*z, state), from(rho=0.3 /sd(e.z)=0.0003) nolog",
      'display "LL=" %16.10g e(ll)',
      'display "RANK=" e(rank)',
      'display "RHO=" %16.10g _b[rho]',
      'display "SE_RHO=" %16.10g _se[rho]',
      'display "SD=" %16.10g _b[/sd(e.z)]',
      'display "SE_SD=" %16.10g _se[/sd(e.z)]',
      "nlcom _b[/sd(e.z)]^2",
      'display "NL_VAR=" %16.10g el(r(b),1,1)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RANK"), 2)
  expect_manual_num_approx(res, "LL", r_ll, tol = 1e-3)
  expect_manual_num_approx(res, "RHO", r_rho, tol = 1e-4)
  expect_manual_num_approx(res, "SE_RHO", r_se_rho, tol = 1e-3)
  expect_manual_num_approx(res, "SD", r_sd, tol = 1e-6)
  expect_manual_num_approx(res, "SE_SD", r_se_sd, tol = 1e-5)
  expect_manual_num_approx(res, "NL_VAR", r_sd^2, tol = 1e-9)

  # Mixed-scale 2-observable DSGE (ys ~ 1e-4 vs p ~ 2) must pass Iskrev identification without noidencheck
  p_vec <- as.numeric(df$p) - mean(as.numeric(df$p))
  fit_p <- stats::arima(p_vec, order = c(1, 0, 0), include.mean = FALSE, method = "ML")
  res_mix <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "generate ys = y / 10000",
      "dsge (ys = z1) (p = z2) ///",
      "     (F.z1 = {rho1}*z1, state) ///",
      "     (F.z2 = {rho2}*z2, state), ///",
      "     from(rho1=0.3 rho2=0.5 /sd(e.z1)=0.0003 /sd(e.z2)=1.0) nolog",
      'display "MIX_ID=" e(idencheck)',
      'display "MIX_RANK=" e(rank)',
      'display "MIX_RHO1=" %16.10g _b[rho1]',
      'display "MIX_RHO2=" %16.10g _b[rho2]',
      'display "MIX_SD1=" %16.10g _b[/sd(e.z1)]',
      'display "MIX_SD2=" %16.10g _b[/sd(e.z2)]'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res_mix$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_mix$status, 0L, info = res_mix$output)
  expect_equal(manual_tag(res_mix, "MIX_ID"), "passed")
  expect_equal(manual_num(res_mix, "MIX_RANK"), 4)
  expect_manual_num_approx(res_mix, "MIX_RHO1", r_rho, tol = 1e-4)
  expect_manual_num_approx(res_mix, "MIX_RHO2", unname(fit_p$coef["ar1"]), tol = 1e-4)
  expect_manual_num_approx(res_mix, "MIX_SD1", r_sd, tol = 1e-6)
  expect_manual_num_approx(res_mix, "MIX_SD2", sqrt(fit_p$sigma2), tol = 1e-4)
})

test_that("audit 3: zero steady state dsgenl with compound Pow/ln, and estat steady, post", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsgenl (p = {beta}*F.p + {kappa}*ln(z) + 0.5*p^2 + ln(1 + p)) ///",
      "       (ln(F.z) = {rho}*ln(z)), ///",
      "       observed(p) exostate(z) linearapprox from(beta=0.96 kappa=0.2 rho=0.7) solve noidencheck",
      "estat steady, post",
      'display "SS_Z=" %16.10g _b[z]',
      'display "SS_P=" %16.10g _b[p]',
      'display "HAS_EV=" rowsof(e(V)) "x" colsof(e(V))'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "SS_Z", 1.0, tol = 1e-8)
  expect_manual_num_approx(res, "SS_P", 0.0, tol = 1e-8)
  expect_equal(manual_tag(res, "HAS_EV"), "2x2")
  expect_false(grepl("(omitted)", res$output, fixed = TRUE))
  expect_true(grepl("Note: Standard errors reported as missing for constrained steady-state values.", res$output, fixed = TRUE))
})

test_that("audit 4: mixed forecast solve (DSGE + identity), predict double/partial/r(103), and time-gap padding", {
  suppressPackageStartupMessages(library(KFAS))
  res <- run_manual_example(
    c(
      'use "rates2.dta", clear',
      "generate p = 400*(ln(gdpdef) - ln(L.gdpdef))",
      "dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "     (x   = F.x - (r - F.p - g), unobserved) ///",
      "     (r   = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), nolog",
      # predict storage type + partial xb + rmse
      "predict double phat, xb rmse(prmse)",
      # too many variables -> r(103)
      "capture predict a b c, xb",
      'display "RC_103=" _rc',
      # mixed forecast with identity
      "generate p_cum = 0",
      "estimates store nk",
      "tsappend, add(4)",
      "forecast create mixm",
      "forecast estimates nk",
      "forecast identity p_cum = L.p_cum + p",
      "forecast solve, prefix(f_) begin(tq(2017q1))",
      'save "mix_out.dta", replace'
    ),
    data = "rates2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RC_103"), 103)
  out <- haven::read_dta(file.path(res$workdir, "mix_out.dta"))
  out <- out[order(out$dateq), ]
  tail_rows <- tail(out, 5)
  expect_true(all(is.finite(tail_rows$f_p)))
  expect_true(all(is.finite(tail_rows$f_p_cum)))
  # f_p_cum[t] = f_p_cum[t-1] + f_p[t]
  for (k in 2:5) {
    expect_equal(tail_rows$f_p_cum[k], tail_rows$f_p_cum[k - 1] + tail_rows$f_p[k], tolerance = 1e-8)
  }

  # Interior time-gap padding: drop 1980q1 (dateq = 80) and compare e(ll) & predict against KFAS
  res_gap <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "drop if dateq == tq(1980q1)",
      "dsge (y = z) (F.z = {rho}*z, state), nolog",
      'display "GAP_N=" e(N)',
      'display "GAP_LL=" %16.10g e(ll)',
      "predict double yhat, xb"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res_gap$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_gap$status, 0L, info = res_gap$output)
  df <- haven::read_dta(manual_data_path("usmacro2"))
  df <- df[order(df$dateq), ]
  y_all <- as.numeric(df$y)
  keep <- df$dateq != 80
  y_dm <- y_all - mean(y_all[keep])
  y_dm[!keep] <- NA_real_
  expect_equal(manual_num(res_gap, "GAP_N"), sum(keep))
  expect_true(grepl(paste0("Number of obs\\s*=\\s*", sum(keep)), res_gap$output, perl = TRUE))
  kfas_ll <- function(th) {
    rho <- th[1]; s <- th[2]
    if (abs(rho) >= 0.9999 || s <= 1e-8) return(-1e12)
    mod <- KFAS::SSModel(
      y_dm ~ -1 + SSMcustom(Z = matrix(1), T = matrix(rho), R = matrix(s),
                            Q = matrix(1), a1 = 0, P1 = matrix(s^2 / (1 - rho^2)), P1inf = matrix(0)),
      H = matrix(0)
    )
    as.numeric(logLik(mod))
  }
  opt <- stats::optim(c(0.3, 3.3), function(p) -kfas_ll(p), method = "BFGS", control = list(reltol = 1e-13))
  expect_manual_num_approx(res_gap, "GAP_LL", -opt$value, tol = 1e-4)
})

test_that("audit 5: e(technique), e(rc)=430 on iterate(1), irf drop multi, linearity checks, and clear all", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (y = z) (F.z = {rho}*z, state), technique(nr) nolog",
      'display "TECH=" e(technique)',
      "irf set tdrop, replace",
      "irf create m1",
      "irf create m2",
      "irf drop m1 m2",
      "irf dir",
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), iterate(1) nolog",
      'display "RC_ITER1=" e(rc)',
      'display "CONV_ITER1=" e(converged)',
      # Linearity rejections: abs(z), multi-var LHS, F.state on RHS
      "capture dsge (y = abs(z)) (F.z = {rho}*z, state), solve noidencheck",
      'display "RC_ABS=" _rc',
      "capture dsge ({a}*y*p = z) (p = z) (F.z = {rho}*z, state), solve noidencheck",
      'display "RC_LHS=" _rc',
      "capture dsge (y = F.z) (F.z = {rho}*z, state), solve noidencheck",
      'display "RC_RHS=" _rc',
      # clear all clears named graphs
      "tsline y, name(gy) nodraw",
      "clear all",
      "capture graph combine gy",
      'display "RC_CLEAR_G=" _rc'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "TECH"), "nr")
  expect_equal(manual_num(res, "RC_ITER1"), 430)
  expect_equal(manual_num(res, "CONV_ITER1"), 0)
  expect_equal(manual_num(res, "RC_ABS"), 498)
  expect_equal(manual_num(res, "RC_LHS"), 198)
  expect_equal(manual_num(res, "RC_RHS"), 198)
  expect_true(manual_num(res, "RC_CLEAR_G") > 0)
})

test_that("audit 6: bayes: dsge qualifiers, constraints, and bayesirf graph default impulse", {
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "bayes, rseed(17) mcmcsize(500) burnin(200) prior({rho}, uniform(-1,1)): dsge (y=z) (F.z={rho}*z, state) if tin(1960q1, 2010q4)",
      'display "B_N=" e(N)',
      "constraint 1 _b[rho] = 0.5",
      "bayes, rseed(17) mcmcsize(300) burnin(100): dsge (y=z) (F.z={rho}*z, state), constraint(1)",
      'display "B_CNS_RHO=" %16.10g el(e(mean),1,1)',
      "bayesirf set birf_def, replace",
      "bayesirf create bm, step(6)",
      "bayesirf graph irf",
      'graph export "birf_default.svg", replace',
      'display "BEFORE_CLEAR="',
      "bayesirf table irf, impulse(z) response(y)",
      "clear all",
      'display "AFTER_CLEAR="',
      "bayesirf table irf, impulse(z) response(y)"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # 1960q1 thru 2010q4 = 51 years * 4 = 204 quarters
  expect_equal(manual_num(res, "B_N"), 204)
  expect_manual_num_approx(res, "B_CNS_RHO", 0.5, tol = 1e-8)
  expect_manual_plot_saved(res, "birf_default.svg")
  svg_txt <- paste(readLines(file.path(res$workdir, "birf_default.svg"), warn = FALSE), collapse = "\n")
  expect_true(grepl("z -&gt; ", svg_txt, fixed = TRUE))
  before_sec <- manual_section(res, "BEFORE_CLEAR=", "AFTER_CLEAR=")
  after_sec <- manual_section(res, "AFTER_CLEAR=")
  expect_true(grepl("Results from bm", before_sec$output, fixed = TRUE))
  expect_false(grepl("Results from bm", after_sec$output, fixed = TRUE))

  # bayesirf set must respect --sandbox
  sb_parent <- tempfile("dodo-birf-sb-")
  sb_dir <- file.path(sb_parent, "work")
  dir.create(sb_dir, recursive = TRUE)
  on.exit(unlink(sb_parent, recursive = TRUE), add = TRUE)
  sb_script <- file.path(sb_dir, "sb.do")
  writeLines("bayesirf set ../escape_irf, replace", sb_script)
  sb_res <- rhea::run_dodo(script = sb_script, workdir = sb_dir, ignore_cd = FALSE, extra_args = c("--sandbox"))
  expect_true(sb_res$status != 0L, info = sb_res$output)
  expect_match(sb_res$output, "sandbox violation")
  expect_false(file.exists(file.path(sb_parent, "escape_irf.irf")))
})
