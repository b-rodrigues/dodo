test_that("poisson matches exact MLE, exposure, robust/cluster VCE, predict, and margins", {
  set.seed(20260710)
  n <- 300
  g <- rep(1:30, each = 10)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  expo <- runif(n, 0.5, 3.0)
  eta_true <- 0.3 + 0.5 * x1 - 0.35 * x2 + log(expo)
  y <- rpois(n, exp(eta_true))
  df <- data.frame(y = y, x1 = x1, x2 = x2, expo = expo, g = g)

  # Exact MLE via R glm (identical Poisson MLE & OIM SEs)
  fit_oim <- glm(y ~ x1 + x2 + offset(log(expo)), family = poisson(), data = df)
  b_r <- coef(fit_oim)
  se_r <- sqrt(diag(vcov(fit_oim)))
  ll_r <- as.numeric(logLik(fit_oim))
  fit_null <- glm(y ~ 1 + offset(log(expo)), family = poisson(), data = df)
  ll0_r <- as.numeric(logLik(fit_null))
  chi2_r <- 2 * (ll_r - ll0_r)
  r2p_r <- 1 - ll_r / ll0_r

  # Exact Stata [P] _robust VCE for Poisson (no exposure)
  fit_plain <- glm(y ~ x1 + x2, family = poisson(), data = df)
  X <- model.matrix(fit_plain)
  mu_hat <- fitted(fit_plain)
  bread <- vcov(fit_plain)
  res <- df$y - mu_hat
  meat_rob <- crossprod(X * res)
  v_rob <- (n / (n - 1)) * (bread %*% meat_rob %*% bread)
  se_rob_stata <- sqrt(diag(v_rob))

  # Exact Stata cluster VCE for Poisson
  score_mat <- X * res
  clust_scores <- rowsum(score_mat, group = df$g)
  G <- nrow(clust_scores)
  meat_cl <- crossprod(clust_scores)
  v_cl <- (G / (G - 1)) * (bread %*% meat_cl %*% bread)
  se_cl_stata <- sqrt(diag(v_cl))

  # Exact AME for x1 under plain Poisson: mean(mu_hat * b_x1)
  ame_x1_exact <- mean(mu_hat * coef(fit_plain)[["x1"]])

  tmp <- tempfile("dodo-poisson-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "pois.dta"))

  s <- file.path(tmp, "test_pois.do")
  writeLines(c(
    'use "pois.dta", clear',
    'poisson y x1 x2, exposure(expo)',
    'display "B1=" %18.10f _b[x1]',
    'display "B2=" %18.10f _b[x2]',
    'display "BC=" %18.10f _b[_cons]',
    'display "SE1=" %18.10f _se[x1]',
    'display "SE2=" %18.10f _se[x2]',
    'display "LL=" %18.10f e(ll)',
    'display "LL0=" %18.10f e(ll_0)',
    'display "CHI2=" %18.10f e(chi2)',
    'display "R2P=" %18.10f e(r2_p)',
    'predict mu_expo',
    'save "pois_pred.dta", replace',
    'poisson y x1 x2, vce(robust)',
    'display "SER1=" %18.10f _se[x1]',
    'display "SER2=" %18.10f _se[x2]',
    'poisson y x1 x2, vce(cluster g)',
    'display "SEC1=" %18.10f _se[x1]',
    'display "SEC2=" %18.10f _se[x2]',
    'poisson y x1 x2',
    'margins, dydx(x1)',
    'matrix mb = r(b)',
    'display "AME1=" %18.10f mb[1,1]'
  ), s)

  res_dodo <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res_dodo$status, 0L, info = paste(res_dodo$output, collapse = "\n"))
  out <- paste(res_dodo$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(get_val("B1"), b_r[["x1"]], tolerance = 1e-6)
  expect_equal(get_val("B2"), b_r[["x2"]], tolerance = 1e-6)
  expect_equal(get_val("BC"), b_r[["(Intercept)"]], tolerance = 1e-6)
  expect_equal(get_val("SE1"), se_r[["x1"]], tolerance = 1e-6)
  expect_equal(get_val("SE2"), se_r[["x2"]], tolerance = 1e-6)
  expect_equal(get_val("LL"), ll_r, tolerance = 1e-5)
  expect_equal(get_val("LL0"), ll0_r, tolerance = 1e-5)
  expect_equal(get_val("CHI2"), chi2_r, tolerance = 1e-5)
  expect_equal(get_val("R2P"), r2p_r, tolerance = 1e-6)

  expect_equal(get_val("SER1"), se_rob_stata[["x1"]], tolerance = 1e-6)
  expect_equal(get_val("SER2"), se_rob_stata[["x2"]], tolerance = 1e-6)
  expect_equal(get_val("SEC1"), se_cl_stata[["x1"]], tolerance = 1e-6)
  expect_equal(get_val("SEC2"), se_cl_stata[["x2"]], tolerance = 1e-6)
  expect_equal(get_val("AME1"), ame_x1_exact, tolerance = 1e-5)

  pred_df <- haven::read_dta(file.path(tmp, "pois_pred.dta"))
  expect_equal(as.numeric(pred_df$mu_expo), as.numeric(fitted(fit_oim)), tolerance = 1e-5)
})

test_that("ologit matches exact ordered logistic MLE, cutpoints, and predicted probabilities", {
  set.seed(20260711)
  n <- 350
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  lat <- 0.8 * x1 - 0.6 * x2 + rlogis(n)
  y <- ifelse(lat < -0.5, 1, ifelse(lat < 0.9, 2, 3))
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  # Direct exact MLE of Stata ologit log-likelihood
  neg_ll <- function(par) {
    b1 <- par[1]; b2 <- par[2]; c1 <- par[3]; c2 <- par[4]
    if (c2 <= c1) return(1e12)
    eta <- b1 * x1 + b2 * x2
    p1 <- plogis(c1 - eta)
    p2 <- plogis(c2 - eta) - p1
    p3 <- 1 - plogis(c2 - eta)
    pr <- ifelse(y == 1, p1, ifelse(y == 2, p2, p3))
    if (any(pr <= 0)) return(1e12)
    -sum(log(pr))
  }
  opt <- optim(c(0, 0, -0.5, 0.5), neg_ll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-13, maxit = 500))
  par_r <- opt$par
  se_r <- sqrt(diag(solve(opt$hessian)))
  ll_r <- -opt$value
  tab <- table(y)
  ll0_r <- sum(tab * log(tab / n))

  tmp <- tempfile("dodo-ologit-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "olog.dta"))

  s <- file.path(tmp, "test_ologit.do")
  writeLines(c(
    'use "olog.dta", clear',
    'ologit y x1 x2',
    'display "B1=" %18.10f _b[x1]',
    'display "B2=" %18.10f _b[x2]',
    'display "C1=" %18.10f _b[/cut1]',
    'display "C2=" %18.10f _b[/cut2]',
    'display "SE1=" %18.10f _se[x1]',
    'display "SE2=" %18.10f _se[x2]',
    'display "SEC1=" %18.10f _se[/cut1]',
    'display "SEC2=" %18.10f _se[/cut2]',
    'display "LL=" %18.10f e(ll)',
    'display "LL0=" %18.10f e(ll_0)',
    'display "KCAT=" e(k_cat)',
    'predict p1, outcome(1)',
    'predict p2, outcome(2)',
    'predict p3, outcome(3)',
    'save "olog_pred.dta", replace'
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
  expect_equal(get_val("C1"), par_r[3], tolerance = 1e-5)
  expect_equal(get_val("C2"), par_r[4], tolerance = 1e-5)
  expect_equal(get_val("SE1"), se_r[1], tolerance = 1e-4)
  expect_equal(get_val("SE2"), se_r[2], tolerance = 1e-4)
  expect_equal(get_val("SEC1"), se_r[3], tolerance = 1e-4)
  expect_equal(get_val("SEC2"), se_r[4], tolerance = 1e-4)
  expect_equal(get_val("LL"), ll_r, tolerance = 1e-5)
  expect_equal(get_val("LL0"), ll0_r, tolerance = 1e-5)
  expect_equal(get_val("KCAT"), 3)

  pred_df <- haven::read_dta(file.path(tmp, "olog_pred.dta"))
  expect_equal(as.numeric(pred_df$p1 + pred_df$p2 + pred_df$p3), rep(1.0, n), tolerance = 1e-6)
  eta_r <- par_r[1] * x1 + par_r[2] * x2
  expect_equal(as.numeric(pred_df$p1), plogis(par_r[3] - eta_r), tolerance = 1e-5)
})

test_that("mlogit matches exact multinomial logit MLE, baseoutcome, and predictions", {
  set.seed(20260712)
  n <- 360
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  # Category 2 is base (most frequent)
  eta1 <- -0.6 + 0.7 * x1 - 0.4 * x2
  eta3 <- -0.8 - 0.5 * x1 + 0.6 * x2
  denom <- 1 + exp(eta1) + exp(eta3)
  p1 <- exp(eta1) / denom
  p2 <- 1 / denom
  p3 <- exp(eta3) / denom
  u <- runif(n)
  y <- ifelse(u < p1, 1, ifelse(u < p1 + p2, 2, 3))
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  # Direct exact MLE with base = 2
  neg_ll <- function(par) {
    e1 <- par[1] * x1 + par[2] * x2 + par[3]
    e3 <- par[4] * x1 + par[5] * x2 + par[6]
    d <- 1 + exp(e1) + exp(e3)
    ll <- ifelse(y == 1, e1 - log(d), ifelse(y == 3, e3 - log(d), -log(d)))
    -sum(ll)
  }
  opt <- optim(rep(0, 6), neg_ll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-13, maxit = 500))
  par_r <- opt$par
  se_r <- sqrt(diag(solve(opt$hessian)))
  ll_r <- -opt$value

  tmp <- tempfile("dodo-mlogit-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "mlog.dta"))

  s <- file.path(tmp, "test_mlogit.do")
  writeLines(c(
    'use "mlog.dta", clear',
    'mlogit y x1 x2',
    'display "BASE=" e(baseout)',
    'display "KOUT=" e(k_out)',
    'display "B1_1=" %18.10f _b[1:x1]',
    'display "B1_2=" %18.10f _b[1:x2]',
    'display "B1_C=" %18.10f _b[1:_cons]',
    'display "B3_1=" %18.10f _b[3:x1]',
    'display "B3_2=" %18.10f _b[3:x2]',
    'display "B3_C=" %18.10f _b[3:_cons]',
    'display "SE1_1=" %18.10f _se[1:x1]',
    'display "SE3_2=" %18.10f _se[3:x2]',
    'display "LL=" %18.10f e(ll)',
    'predict p1, outcome(1)',
    'predict p2, outcome(2)',
    'predict p3, outcome(3)',
    'save "mlog_pred.dta", replace',
    'mlogit y x1 x2, baseoutcome(1)',
    'display "BASE2=" e(baseout)',
    'display "LL2=" %18.10f e(ll)'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(get_val("BASE"), 2)
  expect_equal(get_val("KOUT"), 3)
  expect_equal(get_val("B1_1"), par_r[1], tolerance = 1e-5)
  expect_equal(get_val("B1_2"), par_r[2], tolerance = 1e-5)
  expect_equal(get_val("B1_C"), par_r[3], tolerance = 1e-5)
  expect_equal(get_val("B3_1"), par_r[4], tolerance = 1e-5)
  expect_equal(get_val("B3_2"), par_r[5], tolerance = 1e-5)
  expect_equal(get_val("B3_C"), par_r[6], tolerance = 1e-5)
  expect_equal(get_val("SE1_1"), se_r[1], tolerance = 1e-4)
  expect_equal(get_val("SE3_2"), se_r[5], tolerance = 1e-4)
  expect_equal(get_val("LL"), ll_r, tolerance = 1e-5)
  expect_equal(get_val("BASE2"), 1)
  expect_equal(get_val("LL2"), ll_r, tolerance = 1e-5)

  pred_df <- haven::read_dta(file.path(tmp, "mlog_pred.dta"))
  expect_equal(as.numeric(pred_df$p1 + pred_df$p2 + pred_df$p3), rep(1.0, n), tolerance = 1e-6)
})

test_that("mi impute poisson + mi estimate: poisson recovers count slope under MAR", {
  set.seed(20260713)
  n <- 300
  x <- rnorm(n)
  y <- rpois(n, exp(0.5 + 0.6 * x))
  y[runif(n) < plogis(-1.0 + 0.5 * x)] <- NA_real_
  df <- data.frame(x = x, y = y)

  tmp <- tempfile("dodo-mi-pois-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "mi_pois.dta"))

  s <- file.path(tmp, "mi_pois.do")
  writeLines(c(
    'use "mi_pois.dta", clear',
    'mi set wide',
    'mi register imputed y',
    'mi impute poisson y x, add(10) rseed(777)',
    'mi estimate, post: poisson y x',
    'display "MI_BX=" %18.10f _b[x]',
    'display "MI_SEX=" %18.10f _se[x]'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("MI_BX"), 0.6, tolerance = 0.15)
  expect_gt(get_val("MI_SEX"), 0.01)
})

test_that("poisson, ologit, and mlogit match UCLA OARC published real Stata output tables digit-for-digit", {
  root <- repo_root()
  ucla_dir <- file.path(root, "references", "ucla")
  pois_dta <- file.path(ucla_dir, "poisson_sim.dta")
  olog_dta <- file.path(ucla_dir, "ologit.dta")
  mlog_dta <- file.path(ucla_dir, "mlogit.dta")
  skip_if_not(
    file.exists(pois_dta) && file.exists(olog_dta) && file.exists(mlog_dta),
    "Local UCLA OARC reference .dta files not present in references/ucla/"
  )

  tmp <- tempfile("dodo-ucla-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "ucla_oracle.do")
  writeLines(c(
    sprintf('use "%s", clear', pois_dta),
    'poisson num_awards i.prog math, vce(robust)',
    'display "P_LL=" %18.10f e(ll)',
    'display "P_R2P=" %18.10f e(r2_p)',
    'display "P_B2=" %18.10f _b[2.prog]',
    'display "P_SE2=" %18.10f _se[2.prog]',
    'display "P_B3=" %18.10f _b[3.prog]',
    'display "P_SE3=" %18.10f _se[3.prog]',
    'display "P_BM=" %18.10f _b[math]',
    'display "P_SEM=" %18.10f _se[math]',
    'display "P_BC=" %18.10f _b[_cons]',
    'display "P_SEC=" %18.10f _se[_cons]',
    sprintf('use "%s", clear', olog_dta),
    'ologit apply i.pared i.public gpa',
    'display "O_LL=" %18.10f e(ll)',
    'display "O_R2P=" %18.10f e(r2_p)',
    'display "O_B1=" %18.10f _b[1.pared]',
    'display "O_SE1=" %18.10f _se[1.pared]',
    'display "O_B2=" %18.10f _b[1.public]',
    'display "O_SE2=" %18.10f _se[1.public]',
    'display "O_BG=" %18.10f _b[gpa]',
    'display "O_SEG=" %18.10f _se[gpa]',
    'display "O_C1=" %18.10f _b[/cut1]',
    'display "O_SEC1=" %18.10f _se[/cut1]',
    'display "O_C2=" %18.10f _b[/cut2]',
    'display "O_SEC2=" %18.10f _se[/cut2]',
    sprintf('use "%s", clear', mlog_dta),
    'mlogit ice_cream video puzzle female',
    'display "M_LL=" %18.10f e(ll)',
    'display "M_R2P=" %18.10f e(r2_p)',
    'display "M_BASE=" e(baseout)',
    'display "M_1V=" %18.10f _b[1:video]',
    'display "M_1VSE=" %18.10f _se[1:video]',
    'display "M_1P=" %18.10f _b[1:puzzle]',
    'display "M_1F=" %18.10f _b[1:female]',
    'display "M_1C=" %18.10f _b[1:_cons]',
    'display "M_3V=" %18.10f _b[3:video]',
    'display "M_3P=" %18.10f _b[3:puzzle]',
    'display "M_3F=" %18.10f _b[3:female]',
    'display "M_3C=" %18.10f _b[3:_cons]',
    'display "M_3CSE=" %18.10f _se[3:_cons]'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  # UCLA OARC Stata DAE: poisson num_awards i.prog math, vce(robust)
  expect_equal(get_val("P_LL"), -182.75225, tolerance = 1e-5)
  expect_equal(get_val("P_R2P"), 0.2118, tolerance = 1e-4)
  expect_equal(get_val("P_B2"), 1.083859, tolerance = 1e-5)
  expect_equal(get_val("P_SE2"), 0.3218538, tolerance = 1e-5)
  expect_equal(get_val("P_B3"), 0.3698092, tolerance = 1e-5)
  expect_equal(get_val("P_SE3"), 0.4014221, tolerance = 1e-5)
  expect_equal(get_val("P_BM"), 0.0701524, tolerance = 1e-5)
  expect_equal(get_val("P_SEM"), 0.0104614, tolerance = 1e-5)
  expect_equal(get_val("P_BC"), -5.247124, tolerance = 1e-5)
  expect_equal(get_val("P_SEC"), 0.6476195, tolerance = 1e-5)

  # UCLA OARC Stata DAE: ologit apply i.pared i.public gpa
  expect_equal(get_val("O_LL"), -358.51244, tolerance = 1e-5)
  expect_equal(get_val("O_R2P"), 0.0326, tolerance = 1e-4)
  expect_equal(get_val("O_B1"), 1.047664, tolerance = 1e-5)
  expect_equal(get_val("O_SE1"), 0.2657891, tolerance = 1e-5)
  expect_equal(get_val("O_B2"), -0.0586828, tolerance = 1e-5)
  expect_equal(get_val("O_SE2"), 0.2978588, tolerance = 1e-5)
  expect_equal(get_val("O_BG"), 0.6157458, tolerance = 1e-5)
  expect_equal(get_val("O_SEG"), 0.2606311, tolerance = 1e-5)
  expect_equal(get_val("O_C1"), 2.203323, tolerance = 1e-5)
  expect_equal(get_val("O_SEC1"), 0.7795353, tolerance = 1e-5)
  expect_equal(get_val("O_C2"), 4.298767, tolerance = 1e-5)
  expect_equal(get_val("O_SEC2"), 0.8043147, tolerance = 1e-5)

  # UCLA OARC Stata Annotated Output: mlogit ice_cream video puzzle female
  expect_equal(get_val("M_LL"), -194.03485, tolerance = 1e-5)
  expect_equal(get_val("M_R2P"), 0.0786, tolerance = 1e-4)
  expect_equal(get_val("M_BASE"), 2)
  expect_equal(get_val("M_1V"), -0.0235647, tolerance = 1e-5)
  expect_equal(get_val("M_1VSE"), 0.0209747, tolerance = 1e-5)
  expect_equal(get_val("M_1P"), -0.0389243, tolerance = 1e-5)
  expect_equal(get_val("M_1F"), 0.8166202, tolerance = 1e-5)
  expect_equal(get_val("M_1C"), 1.912256, tolerance = 1e-5)
  expect_equal(get_val("M_3V"), 0.022922, tolerance = 1e-5)
  expect_equal(get_val("M_3P"), 0.0430036, tolerance = 1e-5)
  expect_equal(get_val("M_3F"), -0.032862, tolerance = 1e-5)
  expect_equal(get_val("M_3C"), -4.057323, tolerance = 1e-5)
  expect_equal(get_val("M_3CSE"), 1.222939, tolerance = 1e-5)
})
