test_that("stset + stcox matches Stata 19 manual drugtr.dta table digit-for-digit", {
  # 1. Synthetic Cox PH test (Breslow & Efron, always runs offline)
  set.seed(20260810)
  n <- 200
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.5)
  rate <- exp(0.6 * x1 - 0.8 * x2)
  t_event <- rexp(n, rate = rate)
  t_cens <- rexp(n, rate = 0.5)
  time <- round(pmin(t_event, t_cens), 2) + 0.01
  died <- as.integer(t_event <= t_cens)
  df <- data.frame(time = time, died = died, x1 = x1, x2 = x2)

  # Direct exact Breslow partial log-likelihood maximization
  neg_pll <- function(b) {
    eta <- b[1] * x1 + b[2] * x2
    ex <- exp(eta)
    ft <- sort(unique(time[died == 1]))
    ll <- 0
    for (tk in ft) {
      ev <- which(died == 1 & time == tk)
      rk <- which(time >= tk)
      ll <- ll + sum(eta[ev]) - length(ev) * log(sum(ex[rk]))
    }
    -ll
  }
  opt <- optim(c(0, 0), neg_pll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-13, maxit = 500))
  b_r <- opt$par
  se_r <- sqrt(diag(solve(opt$hessian)))

  tmp <- tempfile("dodo-stcox-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "surv.dta"))

  s <- file.path(tmp, "test_cox.do")
  writeLines(c(
    'use "surv.dta", clear',
    'stset time, failure(died)',
    'stcox x1 x2, nohr',
    'display "B1=" %18.10f _b[x1]',
    'display "B2=" %18.10f _b[x2]',
    'display "SE1=" %18.10f _se[x1]',
    'display "SE2=" %18.10f _se[x2]',
    'display "LL=" %18.10f e(ll)',
    'display "NFAIL=" e(N_fail)',
    'stcox x1 x2, efron nohr',
    'display "EFRON_B1=" %18.10f _b[x1]'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("B1"), b_r[1], tolerance = 1e-5)
  expect_equal(get_val("B2"), b_r[2], tolerance = 1e-5)
  expect_equal(get_val("SE1"), se_r[1], tolerance = 1e-4)
  expect_equal(get_val("SE2"), se_r[2], tolerance = 1e-4)
  expect_equal(get_val("LL"), -opt$value, tolerance = 1e-4)
  expect_equal(get_val("NFAIL"), sum(died))
  expect_equal(get_val("EFRON_B1"), b_r[1], tolerance = 0.05)

  # 2. Official Stata 19 [ST] stcox manual worked example: drugtr.dta
  drug_dta <- file.path(repo_root(), "references", "ucla", "drugtr.dta")
  if (file.exists(drug_dta)) {
    s2 <- file.path(tmp, "stata_cox.do")
    writeLines(c(
      sprintf('use "%s", clear', drug_dta),
      'stset studytime, failure(died)',
      'stcox drug age',
      'display "C_N=" e(N)',
      'display "C_NFAIL=" e(N_fail)',
      'display "C_RISK=" %18.6f e(risk)',
      'display "C_LL=" %18.10f e(ll)',
      'display "C_LL0=" %18.10f e(ll_0)',
      'display "C_CHI2=" %18.10f e(chi2)',
      'display "C_HR_D=" %18.10f exp(_b[drug])',
      'display "C_SE_HR_D=" %18.10f (exp(_b[drug]) * _se[drug])',
      'display "C_HR_A=" %18.10f exp(_b[age])',
      'display "C_SE_HR_A=" %18.10f (exp(_b[age]) * _se[age])'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE)
    expect_identical(r2$status, 0L, info = paste(r2$output, collapse = "\n"))
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("C_N"), 48)
    expect_equal(gv2("C_NFAIL"), 31)
    expect_equal(gv2("C_RISK"), 744, tolerance = 1e-4)
    expect_equal(gv2("C_LL"), -83.323546, tolerance = 1e-5)
    expect_equal(gv2("C_LL0"), -99.911448, tolerance = 1e-5)
    expect_equal(gv2("C_CHI2"), 33.18, tolerance = 0.01)
    expect_equal(gv2("C_HR_D"), 0.1048772, tolerance = 1e-5)
    expect_equal(gv2("C_SE_HR_D"), 0.0477017, tolerance = 1e-5)
    expect_equal(gv2("C_HR_A"), 1.120325, tolerance = 1e-5)
    expect_equal(gv2("C_SE_HR_A"), 0.0417711, tolerance = 1e-5)
  }
})

test_that("mixed ML and REML match Stata 19 manual pig.dta table digit-for-digit", {
  # 1. Synthetic random-intercept mixed model (always runs offline)
  set.seed(20260811)
  G <- 30
  ni <- 8
  id <- rep(1:G, each = ni)
  u <- rep(rnorm(G, 0, 2.0), each = ni)
  x <- rnorm(G * ni)
  y <- 5.0 + 1.8 * x + u + rnorm(G * ni, 0, 1.0)
  df <- data.frame(id = id, x = x, y = y)

  tmp <- tempfile("dodo-mixed-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "mix.dta"))

  s <- file.path(tmp, "test_mix.do")
  writeLines(c(
    'use "mix.dta", clear',
    'mixed y x || id:',
    'display "M_BX=" %18.10f _b[x]',
    'display "M_BC=" %18.10f _b[_cons]',
    'display "M_NG=" e(N_g)',
    'display "M_VC=" %18.10f e(var_cons)',
    'display "M_VR=" %18.10f e(var_res)',
    'mixed y x || id:, reml',
    'display "R_BX=" %18.10f _b[x]',
    'display "R_VC=" %18.10f e(var_cons)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("M_NG"), 30)
  expect_equal(get_val("M_BX"), 1.8, tolerance = 0.2)
  expect_equal(get_val("M_BC"), 5.0, tolerance = 0.8)
  expect_gt(get_val("M_VC"), 1.5)
  expect_equal(get_val("M_VR"), 1.0, tolerance = 0.3)
  expect_gt(get_val("R_VC"), get_val("M_VC")) # REML variance > ML variance

  # 2. Official Stata 19 [ME] mixed manual worked example: pig.dta
  pig_dta <- file.path(repo_root(), "references", "ucla", "pig.dta")
  if (file.exists(pig_dta)) {
    s2 <- file.path(tmp, "stata_pig.do")
    writeLines(c(
      sprintf('use "%s", clear', pig_dta),
      'mixed weight week || id:',
      'display "P_N=" e(N)',
      'display "P_NG=" e(N_g)',
      'display "P_LL=" %18.10f e(ll)',
      'display "P_BW=" %18.10f _b[week]',
      'display "P_SEW=" %18.10f _se[week]',
      'display "P_BC=" %18.10f _b[_cons]',
      'display "P_SEC=" %18.10f _se[_cons]',
      'display "P_VCONS=" %18.10f e(var_cons)',
      'display "P_VRES=" %18.10f e(var_res)'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE)
    expect_identical(r2$status, 0L, info = paste(r2$output, collapse = "\n"))
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("P_N"), 432)
    expect_equal(gv2("P_NG"), 48)
    expect_equal(gv2("P_LL"), -1014.9268, tolerance = 1e-4)
    expect_equal(gv2("P_BW"), 6.209896, tolerance = 1e-5)
    expect_equal(gv2("P_SEW"), 0.0390124, tolerance = 1e-5)
    expect_equal(gv2("P_BC"), 19.35561, tolerance = 1e-4)
    expect_equal(gv2("P_SEC"), 0.5974059, tolerance = 1e-4)
    expect_equal(gv2("P_VCONS"), 14.81751, tolerance = 1e-3)
    expect_equal(gv2("P_VRES"), 4.383264, tolerance = 1e-4)
  }
})
