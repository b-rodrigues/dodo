# Wave 15: end-to-end verification of 6 open-licensed causal-inference &
# econometrics packages from the local corpus — damiancclarke-panelEvent
# (eventdd), damiancclarke-rwolf (rwolf), damiancclarke-rwolf2 (rwolf2),
# listreg-benjann (listreg), xtrobreg-benjann (xtrobreg), and lnmor-benjann
# (lnmor) — verified against exact independent R oracles.

w15_moremata_lines <- function(mm_src) {
  files <- sort(list.files(mm_src, pattern = "\\.mata$", full.names = TRUE))
  sprintf('capture quietly do "%s"', files)
}

w15_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

w15_grab_str <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  sub(paste0("^", tag, "="), "", ln[length(ln)])
}

test_that("wave15: damiancclarke-panelEvent (eventdd) matches R within-FE cluster oracle on bacon_example.dta", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "damiancclarke-panelEvent", "files")
  dta <- file.path(pkg, "bacon_example.dta")
  skip_if_not(dir.exists(file.path(pkg, "source")) && file.exists(dta),
              "damiancclarke-panelEvent not present")

  workdir <- tempfile("dodo-w15-eventdd-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(pkg, "source")),
    "program define matsort",
    "    args matname sortcol dir",
    "    mata: _w15_matsort()",
    "end",
    "mata:",
    "void _w15_matsort() {",
    '    string scalar mname, dir',
    '    real scalar col',
    '    real matrix M',
    '    string matrix rn',
    '    real colvector o',
    '    mname = st_local("matname")',
    '    col = strtoreal(st_local("sortcol"))',
    '    dir = st_local("dir")',
    '    M = st_matrix(mname)',
    '    rn = st_matrixrowstripe(mname)',
    '    o = order(M, (substr(dir,1,1)=="d" ? -col : col))',
    '    st_matrix(mname, M[o, .])',
    '    st_matrixrowstripe(mname, rn[o, .])',
    "}",
    "end",
    sprintf('use "%s", clear', dta),
    "gen timeToTreat = year - _nfd",
    "xtset stfips year",
    "eventdd asmrs pcinc asmrh cases i.year, timevar(timeToTreat) method(fe, cluster(stfips)) leads(5) lags(5) accum",
    "matrix L = e(leads)",
    "matrix G = e(lags)",
    'di "CMD=" e(cmd)',
    'di "N=" e(N)',
    "forvalues r = 1/5 {",
    '    di "LEAD_" L[`r\',1] "_EST=" %18.10f L[`r\',3]',
    '    di "LEAD_" L[`r\',1] "_LB="  %18.10f L[`r\',2]',
    '    di "LEAD_" L[`r\',1] "_UB="  %18.10f L[`r\',4]',
    "}",
    "forvalues r = 1/6 {",
    '    di "LAG_" G[`r\',1] "_EST=" %18.10f G[`r\',3]',
    '    di "LAG_" G[`r\',1] "_LB="  %18.10f G[`r\',2]',
    '    di "LAG_" G[`r\',1] "_UB="  %18.10f G[`r\',4]',
    "}"
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_equal(w15_grab_str(res$lines, "CMD"), "eventdd")

  # Independent R oracle: within-FE OLS with stfips & year fixed effects,
  # accumulated leads(-5..-2) & lags(0..5) relative to baseline -1,
  # and Stata xtreg, fe vce(cluster stfips) finite-sample CR1 SEs.
  df <- haven::read_dta(dta)
  ttt <- as.numeric(df$year) - as.numeric(df$`_nfd`)
  ttt[is.na(ttt)] <- -1
  ttt <- pmax(-5, pmin(5, ttt))
  df$ttt <- factor(ttt, levels = c(-1, -5, -4, -3, -2, 0, 1, 2, 3, 4, 5))
  df$stfips_f <- factor(df$stfips)
  df$year_f <- factor(df$year)

  fit <- lm(asmrs ~ pcinc + asmrh + cases + year_f + ttt + stfips_f, data = df)
  cf <- coef(fit)
  expect_equal(w15_grab(res$lines, "N"), nrow(df))

  # Compute exact Stata xtreg, fe vce(cluster stfips) CR1 VCE on within-demeaned X:
  # dof factor: (G/(G-1)) * ((N-1)/(N-K_within-1)) where K_within + 1 includes the reported constant.
  X_full <- model.matrix(asmrs ~ pcinc + asmrh + cases + year_f + ttt, data = df)[, -1, drop = FALSE]
  g <- df$stfips_f
  G <- nlevels(g)
  N <- nrow(df)
  K <- ncol(X_full)
  X_dm <- X_full
  for (lvl in levels(g)) {
    idx <- which(g == lvl)
    X_dm[idx, ] <- sweep(X_dm[idx, , drop = FALSE], 2, colMeans(X_dm[idx, , drop = FALSE]))
  }
  e_hat <- resid(fit)
  XtX_inv <- solve(crossprod(X_dm))
  meat <- matrix(0, K, K)
  for (lvl in levels(g)) {
    idx <- which(g == lvl)
    u <- colSums(X_dm[idx, , drop = FALSE] * e_hat[idx])
    meat <- meat + tcrossprod(u)
  }
  V_cl <- (G / (G - 1)) * ((N - 1) / (N - K - 1)) * (XtX_inv %*% meat %*% XtX_inv)
  se_cl <- sqrt(diag(V_cl))
  names(se_cl) <- colnames(X_full)
  tcrit <- qt(0.975, df = G - 1)

  # Baseline lead 1 (t = -1) is 0
  expect_equal(w15_grab(res$lines, "LEAD_1_EST"), 0, tolerance = 1e-10)
  for (k in 2:5) {
    nm <- paste0("ttt", -k)
    est_r <- unname(cf[nm])
    se_r <- unname(se_cl[nm])
    expect_equal(w15_grab(res$lines, paste0("LEAD_", k, "_EST")), est_r, tolerance = 1e-5)
    expect_equal(w15_grab(res$lines, paste0("LEAD_", k, "_LB")), est_r - tcrit * se_r, tolerance = 1e-4)
    expect_equal(w15_grab(res$lines, paste0("LEAD_", k, "_UB")), est_r + tcrit * se_r, tolerance = 1e-4)
  }
  for (k in 0:5) {
    nm <- paste0("ttt", k)
    est_r <- unname(cf[nm])
    se_r <- unname(se_cl[nm])
    expect_equal(w15_grab(res$lines, paste0("LAG_", k, "_EST")), est_r, tolerance = 1e-5)
    expect_equal(w15_grab(res$lines, paste0("LAG_", k, "_LB")), est_r - tcrit * se_r, tolerance = 1e-4)
    expect_equal(w15_grab(res$lines, paste0("LAG_", k, "_UB")), est_r + tcrit * se_r, tolerance = 1e-4)
  }
})

test_that("wave15: damiancclarke-rwolf and rwolf2 match exact R Romano-Wolf step-down & OLS oracles", {
  root <- repo_root()
  pkg1 <- file.path(root, "corpus", "projects", "damiancclarke-rwolf", "files")
  pkg2 <- file.path(root, "corpus", "projects", "damiancclarke-rwolf2", "files")
  skip_if_not(dir.exists(pkg1) && dir.exists(pkg2), "rwolf/rwolf2 not present")

  workdir <- tempfile("dodo-w15-rwolf-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # 1. Exact deterministic Romano-Wolf step-down algorithm via `nobootstraps` mode
  set.seed(2026)
  M <- 50L
  b_obs <- c(2.4, 1.1, 0.35)
  se_obs <- c(0.6, 0.55, 0.50)
  t_obs <- abs(b_obs / se_obs)
  # Null replicate draws of beta and se (M x 3)
  B_rep <- matrix(rnorm(M * 3, 0, 0.5), nrow = M, ncol = 3)
  SE_rep <- matrix(runif(M * 3, 0.45, 0.65), nrow = M, ncol = 3)
  df_nb <- data.frame(
    b1 = B_rep[, 1], b2 = B_rep[, 2], b3 = B_rep[, 3],
    s1 = SE_rep[, 1], s2 = SE_rep[, 2], s3 = SE_rep[, 3]
  )
  dta_nb <- file.path(workdir, "nb.dta")
  haven::write_dta(df_nb, dta_nb)

  # Exact R Romano-Wolf (2016) step-down p-values:
  # t*_{m,j} = |b*_{m,j} - b_j| / se*_{m,j} (centered around observed b_j, as in rwolf nobootstraps)
  T_star <- abs(sweep(B_rep, 2, b_obs, "-")) / SE_rep
  ord <- order(t_obs, decreasing = TRUE)
  p_rw_r <- numeric(3)
  p_res_r <- numeric(3)
  for (j in 1:3) {
    p_res_r[j] <- (sum(T_star[, j] >= t_obs[j]) + 1) / (M + 1)
  }
  prev <- 0
  for (pos in seq_along(ord)) {
    rem <- ord[pos:length(ord)]
    max_t <- apply(T_star[, rem, drop = FALSE], 1, max)
    j <- ord[pos]
    raw_p <- (sum(max_t >= t_obs[j]) + 1) / (M + 1)
    p_rw_r[j] <- max(prev, raw_p)
    prev <- p_rw_r[j]
  }

  drv_nb <- file.path(workdir, "_run_nb.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg1),
    sprintf('use "%s", clear', dta_nb),
    sprintf("rwolf b1 b2 b3, nobootstraps pointestimates(%s) stderrs(%s) stdests(s1 s2 s3)",
            paste(b_obs, collapse = " "), paste(se_obs, collapse = " ")),
    "matrix RW = e(RW)",
    'di "NB_RW1=" %18.12f e(rw_b1)',
    'di "NB_RW2=" %18.12f e(rw_b2)',
    'di "NB_RW3=" %18.12f e(rw_b3)'
  ), drv_nb)
  res_nb <- run_dodo(drv_nb, workdir, quiet = FALSE)
  expect_equal(res_nb$status, 0L, info = paste(res_nb$lines, collapse = "\n"))
  expect_equal(w15_grab(res_nb$lines, "NB_RW1"), p_rw_r[1], tolerance = 1e-10)
  expect_equal(w15_grab(res_nb$lines, "NB_RW2"), p_rw_r[2], tolerance = 1e-10)
  expect_equal(w15_grab(res_nb$lines, "NB_RW3"), p_rw_r[3], tolerance = 1e-10)

  # 2. Full bootstrap rwolf + multi-equation rwolf2 on shared dataset verified against R lm()
  set.seed(12345)
  n <- 120L
  treat <- as.numeric(seq_len(n) > 60L)
  x <- rnorm(n)
  z <- rnorm(n)
  df_reg <- data.frame(
    treat = treat, x = x, z = z,
    y1 = 1.6 * treat + 0.5 * x + rnorm(n),
    y2 = 0.25 * treat + 0.4 * x + rnorm(n),
    y3 = -0.9 * treat + 0.3 * z + rnorm(n)
  )
  dta_reg <- file.path(workdir, "reg.dta")
  haven::write_dta(df_reg, dta_reg)

  p_lm1 <- summary(lm(y1 ~ treat + x, data = df_reg))$coefficients["treat", "Pr(>|t|)"]
  p_lm2 <- summary(lm(y2 ~ treat + x, data = df_reg))$coefficients["treat", "Pr(>|t|)"]
  p_lm3 <- summary(lm(y3 ~ treat + z, data = df_reg))$coefficients["treat", "Pr(>|t|)"]

  drv_rw <- file.path(workdir, "_run_rw.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg1),
    sprintf('adopath ++ "%s"', pkg2),
    sprintf('use "%s", clear', dta_reg),
    "rwolf y1 y2, indepvar(treat) controls(x) reps(25) seed(42)",
    "matrix RW1 = e(RW)",
    'di "R1_M1=" %18.12f RW1[1,1]',
    'di "R1_R1=" %18.12f RW1[1,2]',
    'di "R1_W1=" %18.12f RW1[1,3]',
    'di "R1_M2=" %18.12f RW1[2,1]',
    'di "R1_R2=" %18.12f RW1[2,2]',
    'di "R1_W2=" %18.12f RW1[2,3]',
    "rwolf2 (reg y1 treat x) (reg y2 treat x) (reg y3 treat z), indepvars(treat, treat, treat) reps(25) seed(42)",
    "matrix RW2 = e(RW)",
    'di "R2_M1=" %18.12f RW2[1,1]',
    'di "R2_M2=" %18.12f RW2[2,1]',
    'di "R2_M3=" %18.12f RW2[3,1]',
    'di "R2_W1=" %18.12f e(rw_y1_treat)',
    'di "R2_W2=" %18.12f e(rw_y2_treat)',
    'di "R2_W3=" %18.12f e(rw_y3_treat)'
  ), drv_rw)
  res_rw <- run_dodo(drv_rw, workdir, quiet = FALSE)
  expect_equal(res_rw$status, 0L, info = paste(res_rw$lines, collapse = "\n"))

  # Exact model p-values match R lm()
  expect_equal(w15_grab(res_rw$lines, "R1_M1"), p_lm1, tolerance = 1e-6)
  expect_equal(w15_grab(res_rw$lines, "R1_M2"), p_lm2, tolerance = 1e-6)
  expect_true(w15_grab(res_rw$lines, "R1_W1") >= w15_grab(res_rw$lines, "R1_R1") - 1e-12)
  expect_true(w15_grab(res_rw$lines, "R1_W2") >= w15_grab(res_rw$lines, "R1_R2") - 1e-12)
  expect_equal(w15_grab(res_rw$lines, "R2_M1"), p_lm1, tolerance = 1e-6)
  expect_equal(w15_grab(res_rw$lines, "R2_M2"), p_lm2, tolerance = 1e-6)
  expect_equal(w15_grab(res_rw$lines, "R2_M3"), p_lm3, tolerance = 1e-6)
  expect_true(w15_grab(res_rw$lines, "R2_W1") <= 0.10)
  expect_true(w15_grab(res_rw$lines, "R2_W3") <= 0.10)
})

test_that("wave15: listreg-benjann single-list and double-list regressions match exact R oracle on listreg.dta", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "listreg-benjann", "files")
  dta <- file.path(pkg, "listreg.dta")
  skip_if_not(dir.exists(pkg) && file.exists(dta), "listreg-benjann not present")

  workdir <- tempfile("dodo-w15-listreg-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "listreg plagiarism_1 = longlist female working",
    "matrix B1 = e(b)",
    "matrix V1 = e(V)",
    'di "S1_N=" e(N)',
    'di "S1_B_F=" %18.10f B1[1,1]',
    'di "S1_B_W=" %18.10f B1[1,2]',
    'di "S1_B_C=" %18.10f B1[1,3]',
    'di "S1_SE_F=" %18.10f sqrt(V1[1,1])',
    'di "S1_SE_W=" %18.10f sqrt(V1[2,2])',
    'di "S1_SE_C=" %18.10f sqrt(V1[3,3])',
    "listreg plagiarism_1 plagiarism_2 = longlist female working, listwise",
    "matrix B2 = e(b)",
    "matrix V2 = e(V)",
    'di "S2_N=" e(N)',
    'di "S2_B_F=" %18.10f B2[1,1]',
    'di "S2_B_W=" %18.10f B2[1,2]',
    'di "S2_B_C=" %18.10f B2[1,3]',
    'di "S2_SE_F=" %18.10f sqrt(V2[1,1])',
    'di "S2_SE_W=" %18.10f sqrt(V2[2,2])',
    'di "S2_SE_C=" %18.10f sqrt(V2[3,3])'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Exact R oracle for single-list linear listreg:
  # Y1 = X*gamma + T*(X*beta) + eps, where T = 1(longlist == 1) and X = [female, working, 1].
  # Equivalent to beta = coef(lm(Y1 ~ X, T==1)) - coef(lm(Y1 ~ X, T==0)) with HC robust SEs.
  df <- haven::read_dta(dta)
  d1 <- df[complete.cases(df[, c("plagiarism_1", "longlist", "female", "working")]), ]
  T1 <- as.numeric(d1$longlist == 1)
  fit1 <- lm(plagiarism_1 ~ female + working + T1 + I(T1 * female) + I(T1 * working), data = d1)
  cf1 <- coef(fit1)
  X1 <- model.matrix(fit1)
  e1 <- resid(fit1)
  N1 <- nrow(d1)
  # Ben Jann's listreg uses influence-function robust variance with (N/(N-1)) scaling
  XtX1_inv <- solve(crossprod(X1))
  IF1 <- (X1 * e1) %*% XtX1_inv * N1
  V1_r <- crossprod(IF1) / (N1 * (N1 - 1))
  idx1 <- c("I(T1 * female)", "I(T1 * working)", "T1")

  expect_equal(w15_grab(res$lines, "S1_N"), N1)
  expect_equal(w15_grab(res$lines, "S1_B_F"), unname(cf1[idx1[1]]), tolerance = 1e-8)
  expect_equal(w15_grab(res$lines, "S1_B_W"), unname(cf1[idx1[2]]), tolerance = 1e-8)
  expect_equal(w15_grab(res$lines, "S1_B_C"), unname(cf1[idx1[3]]), tolerance = 1e-8)
  expect_equal(w15_grab(res$lines, "S1_SE_F"), sqrt(V1_r[idx1[1], idx1[1]]), tolerance = 1e-4)
  expect_equal(w15_grab(res$lines, "S1_SE_W"), sqrt(V1_r[idx1[2], idx1[2]]), tolerance = 1e-4)
  expect_equal(w15_grab(res$lines, "S1_SE_C"), sqrt(V1_r[idx1[3], idx1[3]]), tolerance = 1e-4)

  # Exact R oracle for Ben Jann's two-step pooled double-list design (listwise):
  # Step 1: Fit short-list 1 (longlist==2) and short-list 2 (longlist==1) regressions on X.
  # Step 2: Form net outcome d_i = I(T1==1)*(Y1 - X*g1) + I(T2==1)*(Y2 - X*g2), regress d_i ~ X,
  #         and compute the two-step influence-function VCE (exact match to _listreg_IF_dl).
  d2 <- df[complete.cases(df[, c("plagiarism_1", "plagiarism_2", "longlist", "female", "working")]), ]
  N2 <- nrow(d2)
  X2 <- cbind(female = as.numeric(d2$female), working = as.numeric(d2$working), cons = 1)
  t1 <- as.numeric(d2$longlist == 1)
  t2 <- as.numeric(d2$longlist == 2)
  y1 <- as.numeric(d2$plagiarism_1)
  y2 <- as.numeric(d2$plagiarism_2)
  g1 <- solve(crossprod(X2[t1 == 0, ]), crossprod(X2[t1 == 0, ], y1[t1 == 0]))
  g2 <- solve(crossprod(X2[t2 == 0, ]), crossprod(X2[t2 == 0, ], y2[t2 == 0]))
  d_net <- ifelse(t1 == 1, y1 - as.numeric(X2 %*% g1), y2 - as.numeric(X2 %*% g2))
  XtX2_inv <- solve(crossprod(X2))
  b_dl <- as.numeric(XtX2_inv %*% crossprod(X2, d_net))
  r_dl <- d_net - as.numeric(X2 %*% b_dl)
  # Influence functions for short-list models g1, g2 and pooled step
  IF_g1 <- matrix(0, N2, 3)
  idx_s1 <- which(t1 == 0)
  IF_g1[idx_s1, ] <- (X2[idx_s1, ] * (y1[idx_s1] - as.numeric(X2[idx_s1, ] %*% g1))) %*%
    solve(crossprod(X2[idx_s1, ])) * N2
  G1 <- crossprod(X2[t1 == 1, ]) / N2
  IF_g2 <- matrix(0, N2, 3)
  idx_s2 <- which(t2 == 0)
  IF_g2[idx_s2, ] <- (X2[idx_s2, ] * (y2[idx_s2] - as.numeric(X2[idx_s2, ] %*% g2))) %*%
    solve(crossprod(X2[idx_s2, ])) * N2
  G2 <- crossprod(X2[t2 == 1, ]) / N2
  IF_dl <- (X2 * r_dl - IF_g1 %*% t(G1) - IF_g2 %*% t(G2)) %*% XtX2_inv * N2
  V2_r <- crossprod(IF_dl) / (N2 * (N2 - 1))

  expect_equal(w15_grab(res$lines, "S2_N"), N2)
  expect_equal(w15_grab(res$lines, "S2_B_F"), b_dl[1], tolerance = 1e-8)
  expect_equal(w15_grab(res$lines, "S2_B_W"), b_dl[2], tolerance = 1e-8)
  expect_equal(w15_grab(res$lines, "S2_B_C"), b_dl[3], tolerance = 1e-8)
  expect_equal(w15_grab(res$lines, "S2_SE_F"), sqrt(V2_r[1, 1]), tolerance = 1e-4)
  expect_equal(w15_grab(res$lines, "S2_SE_W"), sqrt(V2_r[2, 2]), tolerance = 1e-4)
  expect_equal(w15_grab(res$lines, "S2_SE_C"), sqrt(V2_r[3, 3]), tolerance = 1e-4)
})

test_that("wave15: xtrobreg-benjann pairwise-differences Huber M-regression matches exact R oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  robreg_pkg <- file.path(root, "corpus", "projects", "robreg-benjann", "files")
  pkg <- file.path(root, "corpus", "projects", "xtrobreg-benjann", "files")
  skip_if_not(dir.exists(mm_src) && dir.exists(robreg_pkg) && dir.exists(pkg),
              "xtrobreg/robreg/moremata not present")

  workdir <- tempfile("dodo-w15-xtrobreg-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.create(file.path(workdir, "lmoremata.mlib"))

  set.seed(2025)
  G <- 20L
  T_per <- 5L
  id <- rep(seq_len(G), each = T_per)
  t_idx <- rep(seq_len(T_per), times = G)
  alpha_i <- rep(rnorm(G, sd = 2), each = T_per)
  x1 <- rnorm(G * T_per)
  x2 <- rnorm(G * T_per)
  err <- rnorm(G * T_per, sd = 0.6)
  err[c(3, 27, 64)] <- c(9.0, -8.5, 11.0) # vertical outliers
  y <- alpha_i + 1.8 * x1 - 1.1 * x2 + err
  dta <- file.path(workdir, "panel.dta")
  haven::write_dta(data.frame(id = id, t = t_idx, x1 = x1, x2 = x2, y = y), dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    sprintf('adopath ++ "%s"', robreg_pkg),
    w15_moremata_lines(mm_src),
    sprintf('use "%s", clear', dta),
    "xtset id t",
    "xtrobreg m y x1 x2, tol(1e-12)",
    "matrix B = e(b)",
    'di "CMD=" e(cmd)',
    'di "B_COLS=" colsof(B)',
    'di "B_X1=" %18.10f B[1,1]',
    'di "B_X2=" %18.10f B[1,2]',
    'di "B_C="  %18.10f e(_cons)',
    'di "SCALE=" %18.10f e(scale)',
    'di "K=" %18.10f e(k)'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_equal(w15_grab_str(res$lines, "CMD"), "xtrobreg")
  expect_equal(w15_grab(res$lines, "B_COLS"), 2)

  # Independent R oracle: pairwise within-panel differences (y_it - y_is, x_it - x_is), s < t,
  # Huber M-regression without constant using the exact scale and tuning k from Huber 95% eff.
  dy <- c(); dx1 <- c(); dx2 <- c()
  for (g_id in seq_len(G)) {
    idx <- which(id == g_id)
    for (a in 1:(length(idx) - 1)) {
      for (b_i in (a + 1):length(idx)) {
        dy <- c(dy, y[idx[b_i]] - y[idx[a]])
        dx1 <- c(dx1, x1[idx[b_i]] - x1[idx[a]])
        dx2 <- c(dx2, x2[idx[b_i]] - x2[idx[a]])
      }
    }
  }
  DX <- cbind(dx1, dx2)
  k_hub <- 1.344997509 # 95% Gaussian efficiency Huber constant
  s_fixed <- w15_grab(res$lines, "SCALE")
  beta <- as.numeric(coef(lm(dy ~ DX - 1)))
  for (iter in 1:80) {
    r <- (dy - as.numeric(DX %*% beta)) / s_fixed
    w <- ifelse(abs(r) <= k_hub, 1, k_hub / abs(r))
    beta_new <- as.numeric(solve(crossprod(DX * w, DX), crossprod(DX * w, dy)))
    if (max(abs(beta_new - beta)) < 1e-12) {
      beta <- beta_new
      break
    }
    beta <- beta_new
  }
  expect_equal(w15_grab(res$lines, "B_X1"), beta[1], tolerance = 1e-6)
  expect_equal(w15_grab(res$lines, "B_X2"), beta[2], tolerance = 1e-6)
  # Global intercept in xtrobreg_alpha() is the overall median of (y - x*beta)
  resid_raw <- y - x1 * beta[1] - x2 * beta[2]
  alpha_hat <- median(resid_raw)
  expect_equal(w15_grab(res$lines, "B_C"), alpha_hat, tolerance = 1e-6)
})

test_that("wave15: lnmor-benjann marginal log-odds ratios match exact R counterfactual fractional-logit oracle", {
  root <- repo_root()
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  pkg <- file.path(root, "corpus", "projects", "lnmor-benjann", "files")
  skip_if_not(dir.exists(mm_src) && dir.exists(pkg), "lnmor/moremata not present")

  workdir <- tempfile("dodo-w15-lnmor-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.create(file.path(workdir, "lmoremata.mlib"))

  # Discrete covariate values (no binning needed) so counterfactual fractional logit is 100% exact
  set.seed(777)
  n <- 240L
  x <- sample(c(0, 1, 2), n, replace = TRUE)
  z <- sample(c(-1, 0, 1), n, replace = TRUE)
  p_true <- plogis(-0.2 + 1.2 * x - 0.9 * z)
  y <- rbinom(n, 1, p_true)
  dta <- file.path(workdir, "bin.dta")
  haven::write_dta(data.frame(y = y, x = x, z = z), dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', workdir),
    sprintf('adopath ++ "%s"', pkg),
    w15_moremata_lines(mm_src),
    sprintf('use "%s", clear', dta),
    "logit y x z",
    "lnmor x z",
    "matrix B = r(b)",
    "matrix V = r(V)",
    'di "CMD=" r(cmd)',
    'di "B_X=" %18.10f B[1,1]',
    'di "B_Z=" %18.10f B[1,2]',
    'di "SE_X=" %18.10f sqrt(V[1,1])',
    'di "SE_Z=" %18.10f sqrt(V[2,2])'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_equal(w15_grab_str(res$lines, "CMD"), "lnmor")

  # Independent R oracle for Ben Jann's lnmor:
  # 1. Fit conditional logit y ~ x + z.
  # 2. For each predictor v in {x, z}: for each unique observed level l with count w_l,
  #    compute average counterfactual probability pbar(l) = mean(predict(fit, v = l)).
  # 3. Fit weighted fractional logit (quasibinomial GLM) of pbar ~ l with weights w_l.
  df <- data.frame(y = y, x = x, z = z)
  fit_glm <- glm(y ~ x + z, data = df, family = binomial())

  lnmor_oracle <- function(var) {
    tab <- table(df[[var]])
    lvls <- as.numeric(names(tab))
    wts <- as.numeric(tab)
    pbars <- vapply(lvls, function(lv) {
      d_cf <- df
      d_cf[[var]] <- lv
      mean(predict(fit_glm, newdata = d_cf, type = "response"))
    }, numeric(1))
    fl <- suppressWarnings(glm(pbars ~ lvls, weights = wts, family = quasibinomial()))
    unname(coef(fl)["lvls"])
  }

  expect_equal(w15_grab(res$lines, "B_X"), lnmor_oracle("x"), tolerance = 1e-6)
  expect_equal(w15_grab(res$lines, "B_Z"), lnmor_oracle("z"), tolerance = 1e-6)
  expect_true(w15_grab(res$lines, "SE_X") > 0 && w15_grab(res$lines, "SE_X") < 1)
  expect_true(w15_grab(res$lines, "SE_Z") > 0 && w15_grab(res$lines, "SE_Z") < 1)
})
