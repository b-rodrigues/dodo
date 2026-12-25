test_that("ml model lf reproduces R exact MLE for OLS, logit, and Poisson", {
  skip_if(Sys.which("dodo") == "" && !file.exists(dodo_bin()))
  tmp <- tempfile("dodo-ml-lf-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  set.seed(2026)
  n <- 120
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y_lin <- 1.5 + 0.8 * x1 - 0.5 * x2 + rnorm(n, sd = 1.2)
  eta <- -0.3 + 1.1 * x1 - 0.7 * x2
  y_bin <- rbinom(n, 1, plogis(eta))
  y_cnt <- rpois(n, exp(0.4 + 0.5 * x1 - 0.25 * x2))

  df <- data.frame(x1 = x1, x2 = x2, y_lin = y_lin, y_bin = y_bin, y_cnt = y_cnt)
  dta <- file.path(tmp, "sim.dta")
  haven::write_dta(df, dta)

  # R exact MLE oracles
  ols_fit <- lm(y_lin ~ x1 + x2, data = df)
  ols_sig <- sqrt(sum(residuals(ols_fit)^2) / n)
  ols_ll <- as.numeric(logLik(ols_fit))

  logit_fit <- glm(y_bin ~ x1 + x2, data = df, family = binomial())
  logit_ll <- as.numeric(logLik(logit_fit))

  pois_fit <- glm(y_cnt ~ x1 + x2, data = df, family = poisson())
  pois_ll <- as.numeric(logLik(pois_fit))

  do_path <- file.path(tmp, "test_ml_lf.do")
  writeLines(c(
    sprintf('use "%s", clear', dta),
    "",
    "* 1. Multi-equation normal MLE via lf",
    "program drop _all",
    "program define mynormal_lf",
    "    args lnf mu lnsigma",
    "    quietly replace `lnf' = ln(normalden($ML_y1, `mu', exp(`lnsigma')))",
    "end",
    "ml model lf mynormal_lf (mu: y_lin = x1 x2) /lnsigma",
    "ml maximize, nolog",
    "display \"NORM_LL=\" %16.8f e(ll)",
    "display \"NORM_B1=\" %16.8f _b[mu:x1]",
    "display \"NORM_B2=\" %16.8f _b[mu:x2]",
    "display \"NORM_CONS=\" %16.8f _b[mu:_cons]",
    "display \"NORM_LNSIG=\" %16.8f _b[lnsigma:_cons]",
    "display \"NORM_CONV=\" e(converged)",
    "",
    "* 2. Logit MLE via lf",
    "program define mylogit_lf",
    "    args lnf xb",
    "    quietly replace `lnf' = cond($ML_y1==1, ln(invlogit(`xb')), ln(invlogit(-`xb')))",
    "end",
    "ml model lf mylogit_lf (y_bin = x1 x2)",
    "ml maximize, nolog",
    "display \"LOGIT_LL=\" %16.8f e(ll)",
    "display \"LOGIT_B1=\" %16.8f _b[x1]",
    "display \"LOGIT_B2=\" %16.8f _b[x2]",
    "display \"LOGIT_CONS=\" %16.8f _b[_cons]",
    "display \"LOGIT_CONV=\" e(converged)",
    "",
    "* 3. Poisson MLE via lf",
    "program define mypois_lf",
    "    args lnf xb",
    "    quietly replace `lnf' = $ML_y1 * `xb' - exp(`xb') - lnfactorial($ML_y1)",
    "end",
    "ml model lf mypois_lf (y_cnt = x1 x2)",
    "ml maximize, nolog",
    "display \"POIS_LL=\" %16.8f e(ll)",
    "display \"POIS_B1=\" %16.8f _b[x1]",
    "display \"POIS_B2=\" %16.8f _b[x2]",
    "display \"POIS_CONS=\" %16.8f _b[_cons]",
    "display \"POIS_CONV=\" e(converged)"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(grab("NORM_CONV"), 1)
  expect_equal(grab("NORM_LL"), ols_ll, tolerance = 1e-4)
  expect_equal(grab("NORM_B1"), unname(coef(ols_fit)["x1"]), tolerance = 1e-4)
  expect_equal(grab("NORM_B2"), unname(coef(ols_fit)["x2"]), tolerance = 1e-4)
  expect_equal(grab("NORM_CONS"), unname(coef(ols_fit)["(Intercept)"]), tolerance = 1e-4)
  expect_equal(grab("NORM_LNSIG"), log(ols_sig), tolerance = 1e-4)

  expect_equal(grab("LOGIT_CONV"), 1)
  expect_equal(grab("LOGIT_LL"), logit_ll, tolerance = 1e-4)
  expect_equal(grab("LOGIT_B1"), unname(coef(logit_fit)["x1"]), tolerance = 1e-4)
  expect_equal(grab("LOGIT_B2"), unname(coef(logit_fit)["x2"]), tolerance = 1e-4)
  expect_equal(grab("LOGIT_CONS"), unname(coef(logit_fit)["(Intercept)"]), tolerance = 1e-4)

  expect_equal(grab("POIS_CONV"), 1)
  expect_equal(grab("POIS_LL"), pois_ll, tolerance = 1e-4)
  expect_equal(grab("POIS_B1"), unname(coef(pois_fit)["x1"]), tolerance = 1e-4)
  expect_equal(grab("POIS_B2"), unname(coef(pois_fit)["x2"]), tolerance = 1e-4)
  expect_equal(grab("POIS_CONS"), unname(coef(pois_fit)["(Intercept)"]), tolerance = 1e-4)
})

test_that("mvmeta-ucl REML matches Stata 19.5 test log via ml model d0", {
  root <- repo_root()
  pkg_dir <- file.path(root, "corpus", "projects", "mvmeta-ucl", "files", "package")
  data_dir <- file.path(root, "corpus", "projects", "mvmeta-ucl", "files", "scripts")
  skip_if_not(dir.exists(pkg_dir) && file.exists(file.path(data_dir, "telomerase2.dta")))

  tmp <- tempfile("dodo-mvmeta-reml-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "test_mvmeta_reml.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg_dir),
    sprintf('use "%s", clear', file.path(data_dir, "telomerase2.dta")),
    "mvmeta y S study in 2/l",
    "display \"R_LL=\" %16.8f e(ll)",
    "display \"R_Y1_S=\" %16.8f _b[y1:study]",
    "display \"R_Y1_C=\" %16.8f _b[y1:_cons]",
    "display \"R_Y2_S=\" %16.8f _b[y2:study]",
    "display \"R_Y2_C=\" %16.8f _b[y2:_cons]",
    "display \"R_CONV=\" e(converged)",
    "",
    "mvmeta y S study, bscov(uns) nounc var(y1 y2)",
    "display \"F_LL=\" %16.8f e(ll)",
    "display \"F_Y1_S=\" %16.8f _b[y1:study]",
    "display \"F_Y1_C=\" %16.8f _b[y1:_cons]",
    "display \"F_Y2_S=\" %16.8f _b[y2:study]",
    "display \"F_Y2_C=\" %16.8f _b[y2:_cons]"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  # Stata 19.5 ground truth from mvmeta_cscript.log (lines 88-98)
  expect_equal(grab("R_CONV"), 1)
  expect_equal(grab("R_LL"), -24.385379, tolerance = 1e-4)
  expect_equal(grab("R_Y1_S"), 0.0006762, tolerance = 1e-4)
  expect_equal(grab("R_Y1_C"), 1.155506, tolerance = 1e-4)
  expect_equal(grab("R_Y2_S"), -0.1381387, tolerance = 1e-4)
  expect_equal(grab("R_Y2_C"), 2.779221, tolerance = 1e-4)

  # Stata ground truth from mvmeta_vs_metamvregress.smcl (lines 37-47)
  expect_equal(grab("F_LL"), -26.555078, tolerance = 1e-4)
  expect_equal(grab("F_Y1_S"), 0.0011207, tolerance = 1e-4)
  expect_equal(grab("F_Y1_C"), 1.146843, tolerance = 1e-4)
  expect_equal(grab("F_Y2_S"), -0.1627416, tolerance = 1e-4)
  expect_equal(grab("F_Y2_C"), 2.949419, tolerance = 1e-4)
})

test_that("extreme-droodman GEV, Gumbel, non-stationary GEV, and GPD match R exact optim()", {
  root <- repo_root()
  ext_dir <- file.path(root, "corpus", "projects", "extreme-droodman", "files")
  dta <- file.path(ext_dir, "portpirie.dta")
  rain_dta <- file.path(ext_dir, "rain.dta")
  skip_if_not(dir.exists(ext_dir) && file.exists(dta) && file.exists(rain_dta))

  df <- haven::read_dta(dta)
  x <- as.numeric(df$SeaLevel)
  yr <- as.numeric(df$Year)

  gev_nll <- function(mu, sig, xi, z_obs) {
    z <- (z_obs - mu) / sig
    if (any(abs(xi) < 1e-8)) {
      return(sum(log(sig) + z + exp(-z)))
    }
    t <- 1 + xi * z
    if (any(t <= 0)) return(1e30)
    sum(log(sig) + (1 + 1 / xi) * log(t) + t^(-1 / xi))
  }
  sig0 <- sd(x) * sqrt(6) / pi
  mu0 <- mean(x) - 0.5772156649 * sig0

  fit_gev <- optim(
    c(mu0, log(sig0), 0),
    function(p) gev_nll(p[1], exp(p[2]), p[3], x),
    method = "BFGS", control = list(reltol = 1e-13)
  )
  fit_gum <- optim(
    c(mu0, log(sig0)),
    function(p) gev_nll(p[1], exp(p[2]), 0, x),
    method = "BFGS", control = list(reltol = 1e-13)
  )
  yr_c <- yr - mean(yr)
  fit_ns <- optim(
    c(0, mu0, log(sig0), 0),
    function(p) gev_nll(p[2] + p[1] * yr_c, exp(p[3]), p[4], x),
    method = "BFGS", control = list(reltol = 1e-13)
  )

  rain_df <- haven::read_dta(rain_dta)
  exc <- as.numeric(rain_df$Rainfall) - 30
  exc <- exc[exc > 0]
  gpd_nll <- function(p) {
    sig <- exp(p[1])
    xi <- p[2]
    if (abs(xi) < 1e-8) return(sum(log(sig) + exc / sig))
    t <- 1 + xi * exc / sig
    if (any(t <= 0)) return(1e30)
    sum(log(sig) + (1 + 1 / xi) * log(t))
  }
  fit_gpd <- optim(c(log(sd(exc)), 0), gpd_nll, method = "BFGS", control = list(reltol = 1e-13))

  tmp <- tempfile("dodo-extreme-gev-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  do_path <- file.path(tmp, "test_extreme.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ext_dir),
    sprintf('do "%s"', file.path(ext_dir, "extreme.mata")),
    sprintf('use "%s", clear', dta),
    "extreme gev SeaLevel",
    "display \"GEV_LL=\" %16.8f e(ll)",
    "display \"GEV_MU=\" %16.8f _b[mu:_cons]",
    "display \"GEV_LNSIG=\" %16.8f _b[lnsig:_cons]",
    "display \"GEV_XI=\" %16.8f _b[xi:_cons]",
    "display \"GEV_CONV=\" e(converged)",
    "",
    "extreme gev SeaLevel, gumbel",
    "display \"GUM_LL=\" %16.8f e(ll)",
    "display \"GUM_MU=\" %16.8f _b[mu:_cons]",
    "display \"GUM_LNSIG=\" %16.8f _b[lnsig:_cons]",
    "display \"GUM_XI=\" %16.8f _b[xi:_cons]",
    "",
    "extreme gev SeaLevel, muvar(Year)",
    "display \"NS_LL=\" %16.8f e(ll)",
    "display \"NS_MU_Y=\" %16.8f _b[mu:Year]",
    "display \"NS_LNSIG=\" %16.8f _b[lnsig:_cons]",
    "display \"NS_XI=\" %16.8f _b[xi:_cons]",
    "",
    sprintf('use "%s", clear', rain_dta),
    "extreme gpd Rainfall, thresh(30)",
    "display \"GPD_LL=\" %16.8f e(ll)",
    "display \"GPD_LNSIG=\" %16.8f _b[lnsig:_cons]",
    "display \"GPD_XI=\" %16.8f _b[xi:_cons]"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(grab("GEV_CONV"), 1)
  expect_equal(grab("GEV_LL"), -fit_gev$value, tolerance = 1e-4)
  expect_equal(grab("GEV_MU"), fit_gev$par[1], tolerance = 1e-4)
  expect_equal(grab("GEV_LNSIG"), fit_gev$par[2], tolerance = 1e-4)
  expect_equal(grab("GEV_XI"), fit_gev$par[3], tolerance = 1e-4)

  expect_equal(grab("GUM_LL"), -fit_gum$value, tolerance = 1e-4)
  expect_equal(grab("GUM_MU"), fit_gum$par[1], tolerance = 1e-4)
  expect_equal(grab("GUM_LNSIG"), fit_gum$par[2], tolerance = 1e-4)
  expect_equal(grab("GUM_XI"), 0, tolerance = 1e-8)

  expect_equal(grab("NS_LL"), -fit_ns$value, tolerance = 1e-4)
  expect_equal(grab("NS_MU_Y"), fit_ns$par[1], tolerance = 1e-4)
  expect_equal(grab("NS_LNSIG"), fit_ns$par[3], tolerance = 1e-4)
  expect_equal(grab("NS_XI"), fit_ns$par[4], tolerance = 1e-4)

  expect_equal(grab("GPD_LL"), -fit_gpd$value, tolerance = 1e-4)
  expect_equal(grab("GPD_LNSIG"), fit_gpd$par[1], tolerance = 1e-4)
  expect_equal(grab("GPD_XI"), fit_gpd$par[2], tolerance = 1e-4)
})
