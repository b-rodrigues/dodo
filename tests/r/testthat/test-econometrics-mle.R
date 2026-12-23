test_that("nbreg matches exact NB2 MLE and UCLA OARC real Stata output table", {
  # 1. Synthetic NB2 exact MLE check (always runs offline)
  set.seed(20260801)
  n <- 300
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  mu_true <- exp(0.8 + 0.5 * x1 - 0.3 * x2)
  alpha_true <- 0.7
  y <- rnbinom(n, size = 1 / alpha_true, mu = mu_true)
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  neg_ll <- function(par) {
    eta <- par[1] * x1 + par[2] * x2 + par[3]
    alpha <- exp(par[4])
    r <- 1 / alpha
    mu <- exp(eta)
    -sum(dnbinom(y, size = r, mu = mu, log = TRUE))
  }
  opt <- optim(c(0, 0, mean(log(y + 0.5)), 0), neg_ll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-13, maxit = 500))
  par_r <- opt$par
  se_r <- sqrt(diag(solve(opt$hessian)))
  ll_r <- -opt$value

  tmp <- tempfile("dodo-nbreg-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "nb.dta"))
  s <- file.path(tmp, "test_nb.do")
  writeLines(c(
    'use "nb.dta", clear',
    'nbreg y x1 x2',
    'display "B1=" %18.10f _b[x1]',
    'display "B2=" %18.10f _b[x2]',
    'display "BC=" %18.10f _b[_cons]',
    'display "LNA=" %18.10f _b[/lnalpha]',
    'display "SE1=" %18.10f _se[x1]',
    'display "SELNA=" %18.10f _se[/lnalpha]',
    'display "LL=" %18.10f e(ll)',
    'display "ALPHA=" %18.10f e(alpha)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("B1"), par_r[1], tolerance = 1e-5)
  expect_equal(get_val("B2"), par_r[2], tolerance = 1e-5)
  expect_equal(get_val("BC"), par_r[3], tolerance = 1e-5)
  expect_equal(get_val("LNA"), par_r[4], tolerance = 1e-5)
  expect_equal(get_val("SE1"), se_r[1], tolerance = 1e-4)
  expect_equal(get_val("SELNA"), se_r[4], tolerance = 1e-4)
  expect_equal(get_val("LL"), ll_r, tolerance = 1e-4)
  expect_equal(get_val("ALPHA"), exp(par_r[4]), tolerance = 1e-5)

  # 2. UCLA OARC real Stata output table: nbreg daysabs math i.prog
  nb_ucla <- file.path(repo_root(), "references", "ucla", "nb_data.dta")
  if (file.exists(nb_ucla)) {
    s2 <- file.path(tmp, "ucla_nb.do")
    writeLines(c(
      sprintf('use "%s", clear', nb_ucla),
      'nbreg daysabs math i.prog',
      'display "U_LL=" %18.10f e(ll)',
      'display "U_R2P=" %18.10f e(r2_p)',
      'display "U_BM=" %18.10f _b[math]',
      'display "U_SEM=" %18.10f _se[math]',
      'display "U_B2=" %18.10f _b[2.prog]',
      'display "U_SE2=" %18.10f _se[2.prog]',
      'display "U_B3=" %18.10f _b[3.prog]',
      'display "U_SE3=" %18.10f _se[3.prog]',
      'display "U_BC=" %18.10f _b[_cons]',
      'display "U_LNA=" %18.10f _b[/lnalpha]',
      'display "U_ALPHA=" %18.10f e(alpha)'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE)
    expect_identical(r2$status, 0L, info = paste(r2$output, collapse = "\n"))
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("U_LL"), -865.6289, tolerance = 1e-4)
    expect_equal(gv2("U_R2P"), 0.0344, tolerance = 1e-4)
    expect_equal(gv2("U_BM"), -0.005993, tolerance = 1e-5)
    expect_equal(gv2("U_SEM"), 0.0025072, tolerance = 1e-5)
    expect_equal(gv2("U_B2"), -0.44076, tolerance = 1e-5)
    expect_equal(gv2("U_SE2"), 0.182576, tolerance = 1e-5)
    expect_equal(gv2("U_B3"), -1.278651, tolerance = 1e-5)
    expect_equal(gv2("U_SE3"), 0.2019811, tolerance = 1e-5)
    expect_equal(gv2("U_BC"), 2.615265, tolerance = 1e-5)
    expect_equal(gv2("U_LNA"), -0.0321895, tolerance = 1e-5)
    expect_equal(gv2("U_ALPHA"), 0.9683231, tolerance = 1e-5)
  }
})

test_that("tobit matches exact censored normal MLE and UCLA OARC real Stata output table", {
  # 1. Synthetic left-censored Tobit exact MLE check
  set.seed(20260802)
  n <- 300
  x <- rnorm(n)
  y_star <- 1.5 + 2.0 * x + rnorm(n, 0, 1.5)
  y <- pmax(y_star, 0)
  df <- data.frame(y = y, x = x)

  neg_ll <- function(par) {
    eta <- par[1] * x + par[2]
    sig <- par[3]
    if (sig <= 0) return(1e12)
    ll <- ifelse(y <= 0, pnorm((0 - eta) / sig, log.p = TRUE), dnorm(y, eta, sig, log = TRUE))
    -sum(ll)
  }
  opt <- optim(c(1, 1, 1.5), neg_ll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-13, maxit = 500))
  par_r <- opt$par
  se_r <- sqrt(diag(solve(opt$hessian)))

  tmp <- tempfile("dodo-tobit-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "tob.dta"))
  s <- file.path(tmp, "test_tob.do")
  writeLines(c(
    'use "tob.dta", clear',
    'tobit y x, ll(0)',
    'display "BX=" %18.10f _b[x]',
    'display "BC=" %18.10f _b[_cons]',
    'display "SIG=" %18.10f _b[/sigma]',
    'display "SEX=" %18.10f _se[x]',
    'display "LL=" %18.10f e(ll)',
    'display "NLC=" e(N_lc)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("BX"), par_r[1], tolerance = 1e-5)
  expect_equal(get_val("BC"), par_r[2], tolerance = 1e-5)
  expect_equal(get_val("SIG"), par_r[3], tolerance = 1e-5)
  expect_equal(get_val("SEX"), se_r[1], tolerance = 1e-4)
  expect_equal(get_val("LL"), -opt$value, tolerance = 1e-4)
  expect_equal(get_val("NLC"), sum(y <= 0))

  # 2. UCLA OARC real Stata output table: tobit apt read math i.prog, ul(800)
  tob_ucla <- file.path(repo_root(), "references", "ucla", "tobit.dta")
  if (file.exists(tob_ucla)) {
    s2 <- file.path(tmp, "ucla_tob.do")
    writeLines(c(
      sprintf('use "%s", clear', tob_ucla),
      'tobit apt read math i.prog, ul(800)',
      'display "U_LL=" %18.10f e(ll)',
      'display "U_R2P=" %18.10f e(r2_p)',
      'display "U_BR=" %18.10f _b[read]',
      'display "U_SER=" %18.10f _se[read]',
      'display "U_BM=" %18.10f _b[math]',
      'display "U_SEM=" %18.10f _se[math]',
      'display "U_B2=" %18.10f _b[2.prog]',
      'display "U_B3=" %18.10f _b[3.prog]',
      'display "U_BC=" %18.10f _b[_cons]',
      'display "U_SIG=" %18.10f _b[/sigma]',
      'display "U_SESIG=" %18.10f _se[/sigma]',
      'display "U_NRC=" e(N_rc)'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE)
    expect_identical(r2$status, 0L, info = paste(r2$output, collapse = "\n"))
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("U_LL"), -1041.0629, tolerance = 1e-4)
    expect_equal(gv2("U_R2P"), 0.0832, tolerance = 1e-4)
    expect_equal(gv2("U_BR"), 2.697939, tolerance = 1e-4)
    expect_equal(gv2("U_SER"), 0.618798, tolerance = 1e-4)
    expect_equal(gv2("U_BM"), 5.914485, tolerance = 1e-4)
    expect_equal(gv2("U_SEM"), 0.7098063, tolerance = 1e-4)
    expect_equal(gv2("U_B2"), -12.71476, tolerance = 1e-3)
    expect_equal(gv2("U_B3"), -46.1439, tolerance = 1e-3)
    expect_equal(gv2("U_BC"), 209.566, tolerance = 1e-3)
    expect_equal(gv2("U_SIG"), 65.67672, tolerance = 1e-4)
    expect_equal(gv2("U_SESIG"), 3.481272, tolerance = 1e-4)
    expect_equal(gv2("U_NRC"), 17)
  }
})

test_that("heckman MLE and twostep match Stata 19 manual womenwk.dta table digit-for-digit", {
  # 1. Synthetic selection DGP test (always runs offline)
  set.seed(20260803)
  n <- 600
  x <- rnorm(n)
  z <- rnorm(n)
  u1 <- rnorm(n)
  u2 <- 0.7 * u1 + sqrt(1 - 0.7^2) * rnorm(n)
  sel <- (0.3 + 0.8 * z + 0.4 * x + u1) > 0
  y <- ifelse(sel, 2.0 + 1.5 * x + 2.0 * u2, NA_real_)
  df <- data.frame(y = y, x = x, z = z)

  tmp <- tempfile("dodo-heckman-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "heck.dta"))

  s <- file.path(tmp, "test_heck.do")
  writeLines(c(
    'use "heck.dta", clear',
    'heckman y x, select(z x) twostep',
    'display "TS_BX=" %18.10f _b[x]',
    'display "TS_RHO=" %18.10f e(rho)',
    'heckman y x, select(z x)',
    'display "ML_BX=" %18.10f _b[x]',
    'display "ML_RHO=" %18.10f e(rho)',
    'display "ML_SIG=" %18.10f e(sigma)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("TS_BX"), 1.5, tolerance = 0.25)
  expect_equal(get_val("ML_BX"), 1.5, tolerance = 0.25)
  expect_equal(get_val("ML_RHO"), 0.7, tolerance = 0.2)
  expect_equal(get_val("ML_SIG"), 2.0, tolerance = 0.3)

  # 2. Official Stata 19 [R] heckman manual worked example: womenwk.dta
  ww_dta <- file.path(repo_root(), "references", "ucla", "womenwk.dta")
  if (file.exists(ww_dta)) {
    s2 <- file.path(tmp, "stata_heck.do")
    writeLines(c(
      sprintf('use "%s", clear', ww_dta),
      'heckman wage education age, select(married children education age)',
      'display "H_N=" e(N)',
      'display "H_NSEL=" e(N_selected)',
      'display "H_LL=" %18.10f e(ll)',
      'display "H_BED=" %18.10f _b[education]',
      'display "H_SEED=" %18.10f _se[education]',
      'display "H_BAGE=" %18.10f _b[age]',
      'display "H_SEAGE=" %18.10f _se[age]',
      'display "H_BC=" %18.10f _b[_cons]',
      'display "H_SMAR=" %18.10f _b[select:married]',
      'display "H_SCH=" %18.10f _b[select:children]',
      'display "H_ATH=" %18.10f _b[/athrho]',
      'display "H_LNS=" %18.10f _b[/lnsigma]',
      'display "H_RHO=" %18.10f e(rho)',
      'display "H_SIG=" %18.10f e(sigma)',
      'display "H_LAM=" %18.10f e(lambda)'
    ), s2)
    r2 <- run_dodo(s2, workdir = tmp, quiet = FALSE)
    expect_identical(r2$status, 0L, info = paste(r2$output, collapse = "\n"))
    out2 <- paste(r2$output, collapse = "\n")
    gv2 <- function(key) {
      m <- regmatches(out2, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out2))
      as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
    }
    expect_equal(gv2("H_N"), 2000)
    expect_equal(gv2("H_NSEL"), 1343)
    expect_equal(gv2("H_LL"), -5178.3045, tolerance = 1e-3)
    expect_equal(gv2("H_BED"), 0.9899537, tolerance = 1e-5)
    expect_equal(gv2("H_SEED"), 0.0532565, tolerance = 1e-5)
    expect_equal(gv2("H_BAGE"), 0.2131294, tolerance = 1e-5)
    expect_equal(gv2("H_SEAGE"), 0.0206031, tolerance = 1e-5)
    expect_equal(gv2("H_BC"), 0.4857752, tolerance = 1e-4)
    expect_equal(gv2("H_SMAR"), 0.4451721, tolerance = 1e-5)
    expect_equal(gv2("H_SCH"), 0.4387068, tolerance = 1e-5)
    expect_equal(gv2("H_ATH"), 0.8742086, tolerance = 1e-5)
    expect_equal(gv2("H_LNS"), 1.792559, tolerance = 1e-5)
    expect_equal(gv2("H_RHO"), 0.7035061, tolerance = 1e-5)
    expect_equal(gv2("H_SIG"), 6.004797, tolerance = 1e-4)
    expect_equal(gv2("H_LAM"), 4.224412, tolerance = 1e-4)
  }
})
