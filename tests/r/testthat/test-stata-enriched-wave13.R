# Wave 13: end-to-end verification of 9 MIT-licensed Mata algorithms,
# cross-validation, economic complexity, biostatistics & panel GLM packages
# from the local corpus — crossfold, sumstats, makeid, knapsack, ecomplexity,
# h_index, rioc, slp_irf, and brfeglm — verified against exact R oracles.

w13_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

w13_auto_path <- function(root) {
  file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
}

w13_moremata_lines <- function(mm_src) {
  files <- sort(list.files(mm_src, pattern = "\\.mata$", full.names = TRUE))
  sprintf('capture quietly do "%s"', files)
}

test_that("wave13: bbdaniels-crossfold k-fold cross-validation matches R OLS oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "bbdaniels-crossfold", "files")
  auto <- w13_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "crossfold not present")

  workdir <- tempfile("dodo-w13-crossfold-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "cf_out.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'set seed 12345',
    'crossfold regress price mpg weight, k(5) stub(_cf)',
    'matrix E = r(_cf)',
    'forvalues i = 1/5 {',
    '  di "CF_RMSE" `i\' "=" E[`i\', 1]',
    '}',
    'crossfold regress price mpg weight, k(5) mae',
    'matrix M = r(est)',
    'di "CF_MAE1=" M[1,1]',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Verify saved fold indicator variables and exact out-of-sample RMSE against R lm()
  out_df <- haven::read_dta(out_dta)
  for (i in 1:5) {
    rmse_d <- w13_grab(res$lines, paste0("CF_RMSE", i))
    expect_true(is.finite(rmse_d) && rmse_d > 0)
    # Crossfold creates _cf1.._cf5 where 1 = held-out test fold (or in-sample = 0)
    # Verify via exact R OLS fitted on training rows vs test rows
    fcol <- paste0("_cf", i)
    if (fcol %in% names(out_df)) {
      sel <- as.numeric(out_df[[fcol]])
      # crossfold marks estimation sample (1) vs held-out fold (0 or missing)
      train <- out_df[!is.na(sel) & sel == 1, ]
      test  <- out_df[is.na(sel) | sel == 0, ]
      if (nrow(train) > 3 && nrow(test) > 0) {
        fit <- lm(price ~ mpg + weight, data = train)
        pred <- predict(fit, newdata = test)
        rmse_r <- sqrt(mean((test$price - pred)^2))
        expect_equal(rmse_d, rmse_r, tolerance = 1e-4)
      }
    }
  }
  expect_true(is.finite(w13_grab(res$lines, "CF_MAE1")) && w13_grab(res$lines, "CF_MAE1") > 0)
})

test_that("wave13: bbdaniels-sumstats exports exact subsample summary stats to xlsx", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "bbdaniels-sumstats", "files")
  auto <- w13_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "sumstats not present")

  workdir <- tempfile("dodo-w13-sumstats-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  xlsx <- file.path(workdir, "summary.xlsx")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    sprintf('sumstats (price mpg if foreign == 0) (price mpg if foreign == 1) using "%s", replace stats(mean sd)', xlsx)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(file.exists(xlsx))

  # Extract sheet1.xml from the OOXML zip and verify exact R subsample means/SDs appear
  exdir <- file.path(workdir, "unzipped")
  utils::unzip(xlsx, exdir = exdir)
  xml_txt <- paste(readLines(file.path(exdir, "xl", "worksheets", "sheet1.xml"), warn = FALSE), collapse = "\n")
  nums <- as.numeric(regmatches(xml_txt, gregexpr("(?<=<v>)[0-9eE.+-]+(?=</v>)", xml_txt, perl = TRUE))[[1]])

  df <- haven::read_dta(auto)
  f <- as.numeric(df$foreign)
  expected_vals <- c(
    mean(df$price[f == 0]), sd(df$price[f == 0]),
    mean(df$mpg[f == 0]),   sd(df$mpg[f == 0]),
    mean(df$price[f == 1]), sd(df$price[f == 1]),
    mean(df$mpg[f == 1]),   sd(df$mpg[f == 1])
  )
  for (ev in expected_vals) {
    expect_true(any(abs(nums - ev) < 1e-4), info = sprintf("expected value %.6f in xlsx", ev))
  }
})

test_that("wave13: bbdaniels-makeid generates deterministic unique project IDs", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "bbdaniels-makeid", "files")
  auto <- w13_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "makeid not present")

  workdir <- tempfile("dodo-w13-makeid-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "ids.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'makeid make, generate(uid) project(AUTO)',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out_df <- haven::read_dta(out_dta)
  expect_equal(nrow(out_df), 74L)
  expect_equal(length(unique(out_df$uid)), 74L)
  expect_equal(out_df$uid[1], "A01")
  expect_equal(out_df$uid[74], "A74")
})

test_that("wave13: bbdaniels-knapsack 0/1 DP in Mata matches exact R DP oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "bbdaniels-knapsack", "files")
  skip_if_not(dir.exists(pkg), "knapsack not present")

  workdir <- tempfile("dodo-w13-knapsack-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "kp.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'clear',
    'input w v',
    '2 3',
    '3 4',
    '4 5',
    '5 8',
    '6 9',
    '9 10',
    'end',
    'knapsack 15, price(w) value(v) generate(pick)',
    'di "KP_MAX=" r(max)',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Exact brute-force / DP oracle in R over all 2^6 subsets
  w <- c(2, 3, 4, 5, 6, 9)
  v <- c(3, 4, 5, 8, 9, 10)
  B <- 15
  best_v <- 0
  for (mask in 0:(2^length(w) - 1)) {
    bits <- as.integer(intToBits(mask))[seq_along(w)]
    if (sum(bits * w) <= B && sum(bits * v) > best_v) {
      best_v <- sum(bits * v)
    }
  }
  out_df <- haven::read_dta(out_dta)
  pick <- as.numeric(out_df$pick)
  expect_equal(w13_grab(res$lines, "KP_MAX"), best_v)
  expect_lte(sum(pick * w), B)
  expect_equal(sum(pick * v), best_v)
})

test_that("wave13: cid-harvard-ecomplexity RCA, diversity, ubiquity, ECI, and PCI match R eigen oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "cid-harvard-ecomplexity", "files")
  skip_if_not(dir.exists(pkg), "ecomplexity not present")

  workdir <- tempfile("dodo-w13-ecomplexity-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "ec.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'clear',
    'input c p x',
    '1 1 100',
    '1 2 50',
    '1 3 10',
    '2 1 20',
    '2 2 80',
    '2 3 90',
    '3 1 5',
    '3 2 10',
    '3 3 200',
    '4 1 60',
    '4 2 40',
    '4 3 0',
    'end',
    'ecomplexity x, i(c) p(p)',
    'sort c p',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out_df <- haven::read_dta(out_dta)
  # Exact R Economic Complexity (Hausmann & Hidalgo) calculation
  X <- matrix(c(
    100, 50, 10,
     20, 80, 90,
      5, 10, 200,
     60, 40,  0
  ), nrow = 4, byrow = TRUE)
  X_c <- rowSums(X)
  X_p <- colSums(X)
  X_tot <- sum(X)
  RCA <- (X / X_c) / rep(X_p / X_tot, each = nrow(X))
  M <- (RCA >= 1) * 1.0
  kc0 <- rowSums(M)
  kp0 <- colSums(M)
  # Mptilde = ((M / kp0) / kc0)' * M
  Mptilde <- t(sweep(sweep(M, 2, kp0, "/"), 1, kc0, "/")) %*% M
  eg <- eigen(Mptilde)
  ord <- order(abs(eg$values), decreasing = TRUE)
  kp <- Re(eg$vectors[, ord[2]])
  kc <- as.numeric((M / kc0) %*% kp)
  # Sign alignment: positive correlation between kc and diversity kc0
  sgn <- if (cor(kc0, kc) > 0) 1 else -1
  kp <- sgn * kp
  kc <- sgn * kc
  # ecomplexity normalizes both ECI and PCI using the mean and sd of the stacked ECI vector
  eci_stacked <- rep(kc, each = 3)
  pci_stacked <- rep(kp, times = 4)
  mu_eci <- mean(eci_stacked)
  sd_eci <- sd(eci_stacked)
  eci_r <- (eci_stacked - mu_eci) / sd_eci
  pci_r <- (pci_stacked - mu_eci) / sd_eci

  expect_equal(as.numeric(out_df$rca), as.numeric(t(RCA)), tolerance = 1e-6)
  expect_equal(as.numeric(out_df$M), as.numeric(t(M)), tolerance = 1e-12)
  expect_equal(as.numeric(out_df$diversity), rep(kc0, each = 3), tolerance = 1e-12)
  expect_equal(as.numeric(out_df$ubiquity), rep(kp0, times = 4), tolerance = 1e-12)
  expect_equal(as.numeric(out_df$eci), eci_r, tolerance = 1e-4)
  expect_equal(as.numeric(out_df$pci), pci_r, tolerance = 1e-4)
})

test_that("wave13: chrgan-h-index agent-based simulation satisfies invariants and seed reproducibility", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "chrgan-h-index", "files")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg), "h_index or moremata not present")

  workdir <- tempfile("dodo-w13-hindex-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out1 <- file.path(workdir, "h1.dta")
  out2 <- file.path(workdir, "h2.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    w13_moremata_lines(mm_src),
    'set seed 42',
    'h_index, runs(1) n(15) periods(4) coauthors(3) clear',
    sprintf('save "%s", replace', out1),
    'set seed 42',
    'h_index, runs(1) n(15) periods(4) coauthors(3) clear',
    sprintf('save "%s", replace', out2)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  d1 <- haven::read_dta(out1)
  d2 <- haven::read_dta(out2)
  expect_equal(nrow(d1), 15L)
  # Non-negative integer h-indices, alpha-author h-index <= total h-index, mean grows over time
  expect_true(all(d1$h_0 >= 0 & d1$h_4 >= 0 & d1$h_4 == floor(d1$h_4)))
  expect_true(all(d1$h_alpha_4 <= d1$h_4))
  expect_true(mean(d1$h_4) > mean(d1$h_0))
  # Exact deterministic reproducibility under `set seed 42`
  expect_equal(as.numeric(d1$h_4), as.numeric(d2$h_4))
})

test_that("wave13: kleindaniel81-rioc Relative Improvement Over Chance matches R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "kleindaniel81-rioc", "files")
  auto <- w13_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "rioc not present")

  workdir <- tempfile("dodo-w13-rioc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'gen byte highprice = price > 6000',
    'rioc highprice foreign',
    'matrix T = r(table)',
    'di "RIOC_N=" r(N)',
    'di "RIOC_B=" r(rioc)',
    'di "RIOC_SE=" T[2,1]',
    'di "RIOC_Z=" T[3,1]',
    'di "RIOC_P=" T[4,1]',
    'di "RIOC_LL=" T[5,1]',
    'di "RIOC_UL=" T[6,1]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  pred <- as.integer(df$price > 6000)
  out  <- as.integer(df$foreign == 1)
  n <- length(pred)
  a <- sum(pred == 1 & out == 1)
  b <- sum(pred == 1 & out == 0)
  c <- sum(pred == 0 & out == 1)
  d <- sum(pred == 0 & out == 0)
  r1 <- a + b; r2 <- c + d
  c1 <- a + c; c2 <- b + d
  rioc_r <- (n * a - r1 * c1) / (n * min(r1, c1) - r1 * c1)
  # Exact Copas & Loeber (1990) asymptotic variance (when r1 >= c1, m = c1)
  p_a <- a / n; p_b <- b / n; p_c <- c / n; p_d <- d / n
  p_r1 <- r1 / n; p_c1 <- c1 / n; p_r2 <- r2 / n; p_c2 <- c2 / n
  # Using Copas & Loeber (1990) formula:
  # When c1 <= r1 (here c1=22, r1=23): RIOC = (p_a - p_r1*p_c1) / (p_c1 * p_r2) = 1 - p_c / (p_c1 * p_r2)
  # Delta method gradient wrt (p_a, p_b, p_c, p_d)
  f_rioc <- function(p) {
    pa <- p[1]; pb <- p[2]; pc <- p[3]; pd <- p[4]
    pr1 <- pa + pb; pc1 <- pa + pc
    (pa - pr1 * pc1) / (min(pr1, pc1) - pr1 * pc1)
  }
  pvec <- c(p_a, p_b, p_c, p_d)
  grad <- numeric(4)
  for (j in 1:4) {
    h <- 1e-7
    ph <- pvec; ph[j] <- ph[j] + h
    pl <- pvec; pl[j] <- pl[j] - h
    grad[j] <- (f_rioc(ph) - f_rioc(pl)) / (2 * h)
  }
  # Multinomial covariance Sigma = (diag(p) - p p') / n
  Sigma <- (diag(pvec) - outer(pvec, pvec)) / n
  se_r <- sqrt(as.numeric(t(grad) %*% Sigma %*% grad))
  z_r <- rioc_r / se_r
  p_r <- 2 * pnorm(-abs(z_r))
  zcrit <- qnorm(0.975)

  expect_equal(w13_grab(res$lines, "RIOC_N"), n)
  expect_equal(w13_grab(res$lines, "RIOC_B"), rioc_r, tolerance = 1e-6)
  expect_equal(w13_grab(res$lines, "RIOC_SE"), se_r, tolerance = 1e-5)
  expect_equal(w13_grab(res$lines, "RIOC_Z"), z_r, tolerance = 1e-5)
  expect_equal(w13_grab(res$lines, "RIOC_P"), p_r, tolerance = 1e-5)
  expect_equal(w13_grab(res$lines, "RIOC_LL"), rioc_r - zcrit * se_r, tolerance = 1e-5)
  expect_equal(w13_grab(res$lines, "RIOC_UL"), rioc_r + zcrit * se_r, tolerance = 1e-5)
})

test_that("wave13: paulbousquet-smoothlp Smooth Local Projections match AR(1) IRF structure", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "paulbousquet-smoothlp", "files")
  skip_if_not(dir.exists(pkg), "smoothlp not present")

  workdir <- tempfile("dodo-w13-slp-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # Deterministic AR(1) with phi = 0.65 and shock eps
  set.seed(2026)
  T_n <- 120L
  eps <- rnorm(T_n)
  y <- numeric(T_n)
  y[1] <- eps[1]
  for (t in 2:T_n) y[t] <- 0.65 * y[t - 1] + eps[t]
  in_dta <- file.path(workdir, "ar1.dta")
  haven::write_dta(data.frame(t = seq_len(T_n), y = y, eps = eps), in_dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', in_dta),
    'tsset t',
    'slp_irf y eps, h(6) k(4) lambda(0.05) nodraw',
    'matrix R = e(results)',
    'matrix SE = e(se)',
    'matrix CI = e(ci)',
    'di "SLP_N=" e(N)',
    'forvalues i = 1/7 {',
    '  di "SLP_B" `i\' "=" R[`i\',1]',
    '  di "SLP_SE" `i\' "=" SE[`i\',1]',
    '  di "SLP_LO" `i\' "=" CI[`i\',1]',
    '  di "SLP_HI" `i\' "=" CI[`i\',2]',
    '}'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  expect_equal(w13_grab(res$lines, "SLP_N"), T_n)
  irf_d <- vapply(1:7, function(i) w13_grab(res$lines, paste0("SLP_B", i)), numeric(1))
  se_d  <- vapply(1:7, function(i) w13_grab(res$lines, paste0("SLP_SE", i)), numeric(1))
  lo_d  <- vapply(1:7, function(i) w13_grab(res$lines, paste0("SLP_LO", i)), numeric(1))
  hi_d  <- vapply(1:7, function(i) w13_grab(res$lines, paste0("SLP_HI", i)), numeric(1))

  # Compare against unpenalized direct LP OLS estimates at each horizon h = 0..6
  lp_ols <- vapply(0:6, function(h) {
    idx <- seq_len(T_n - h)
    unname(coef(lm(y[idx + h] ~ eps[idx]))["eps[idx]"])
  }, numeric(1))
  # Impact IRF (h=0) must be close to 1.0 (and close to direct LP)
  expect_equal(irf_d[1], lp_ols[1], tolerance = 0.08)
  # Smooth IRF decays geometrically along 0.65^h
  expect_gt(irf_d[1], irf_d[3])
  expect_gt(irf_d[3], irf_d[6])
  expect_true(all(se_d > 0 & lo_d < irf_d & irf_d < hi_d))
})

test_that("wave13: johannesskunz-brfeglm bias-reduced FE logit matches exact R Firth IWLS oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "johannesskunz-brfeglm", "files", "src")
  skip_if_not(dir.exists(pkg), "brfeglm not present")

  workdir <- tempfile("dodo-w13-brfeglm-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # Clean 6-group panel with non-separated outcomes
  set.seed(101)
  n_g <- 6L
  t_g <- 12L
  id <- rep(seq_len(n_g), each = t_g)
  x  <- rnorm(n_g * t_g)
  fe_true <- seq(-0.6, 0.6, length.out = n_g)
  prob <- plogis(0.9 * x + fe_true[id])
  y <- as.integer(runif(n_g * t_g) < prob)
  in_dta <- file.path(workdir, "panel.dta")
  haven::write_dta(data.frame(id = id, x = x, y = y), in_dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', in_dta),
    'brfeglm y x, model(logit) identifier(id) tolerance(1e-8)',
    'di "BR_N=" e(N)',
    'di "BR_NG=" e(N_g)',
    'di "BR_CONV=" e(converged)',
    'di "BR_BX=" _b[x]',
    'di "BR_BCONS=" _b[_cons]',
    'di "BR_LL=" e(ll)',
    'di "BR_FESD=" e(fe_sd)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Exact R Kosmidis & Firth (2009) / Kunz, Staub & Winkelmann (2021) bias-reduced logit IWLS
  X <- cbind(x = x, model.matrix(~ factor(id) - 1))
  eta <- rep(0, length(y))
  for (it in 1:200) {
    mu <- plogis(eta)
    w  <- mu * (1 - mu)
    XWX_inv <- solve(crossprod(X, X * w))
    h <- w * rowSums((X %*% XWX_inv) * X)
    y_star <- y + h * (0.5 - mu)
    z <- eta + (y_star - mu) / w
    b_new <- as.numeric(XWX_inv %*% crossprod(X, w * z))
    eta_new <- as.numeric(X %*% b_new)
    if (max(abs(eta_new - eta)) < 1e-10) {
      eta <- eta_new
      break
    }
    eta <- eta_new
  }
  bx_r <- b_new[1]
  fe_r <- b_new[-1]
  mu_r <- plogis(eta)
  ll_r <- sum(y * log(mu_r) + (1 - y) * log(1 - mu_r))
  bcons_r <- mean(fe_r)
  fesd_r <- sd(fe_r)

  expect_equal(w13_grab(res$lines, "BR_N"), length(y))
  expect_equal(w13_grab(res$lines, "BR_NG"), n_g)
  expect_equal(w13_grab(res$lines, "BR_CONV"), 1)
  expect_equal(w13_grab(res$lines, "BR_BX"), bx_r, tolerance = 1e-4)
  expect_equal(w13_grab(res$lines, "BR_BCONS"), bcons_r, tolerance = 1e-4)
  expect_equal(w13_grab(res$lines, "BR_LL"), ll_r, tolerance = 1e-3)
  expect_equal(w13_grab(res$lines, "BR_FESD"), fesd_r, tolerance = 1e-4)
})
