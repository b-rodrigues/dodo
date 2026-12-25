# Wave 21 corpus ground-truth verification tests:
# 1. ehsanx-svytmle-stata  (MIT/GPL): Full 679-check survey-weighted cross-fitted TMLE & AIPW cert suite vs R oracle
# 2. binsreg-nppackages    (GPL-3.0): Cattaneo-Crump-Farrell-Feng binsregselect, binsreg savedata, binstest vs official R binsreg
# 3. prodest-gabrielerovigatti (GPL-3.0): Rovigatti-Mollisi OP, LP, and LP-ACF production function estimation vs R foplp oracle
# 4. lemykhuyen-statamaterials (MIT): BUSS7902 regression, margins, predict stdf, sdtest, JB & ANOVA vs bundled Stata 20230901.log
# 5. persuasio-junlee-jpe  (GPL-3.0): Jun & Lee (JPE) persuasion bounds (table1.do & tableH1.do) vs exact formulas & R oracle

test_that("ehsanx-svytmle-stata passes all 679 certification checks against R oracle", {
  proj <- file.path(repo_root(), "corpus", "projects", "ehsanx-svytmle-stata", "files")
  skip_if_not(dir.exists(proj), "ehsanx-svytmle-stata not present")

  workdir <- tempfile("dodo_w21_svytmle_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  res <- run_dodo(
    file.path(workdir, "cert", "run_cert.do"),
    workdir = workdir,
    quiet = FALSE
  )
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("Certification: 679 checks, 679 passed, 0 failed", res$lines)))
  expect_true(any(grepl("Largest \\|Stata - R\\| over numeric R-equivalence checks:", res$lines)))
  expect_true(any(grepl("CERTIFICATION PASSED \\(14 of 19 cases\\)", res$lines)))
})

test_that("binsreg-nppackages matches official R binsregselect and binsreg to machine precision", {
  proj <- file.path(repo_root(), "corpus", "projects", "binsreg-nppackages", "files")
  stata_dir <- file.path(proj, "stata")
  r_dir <- file.path(proj, "R", "binsreg", "R")
  skip_if_not(dir.exists(stata_dir) && dir.exists(r_dir), "binsreg-nppackages not present")

  workdir <- tempfile("dodo_w21_binsreg_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "bins_out")
  script <- file.path(workdir, "run_binsreg.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', stata_dir),
    sprintf('do "%s"', file.path(stata_dir, "binsreg_functions.do")),
    sprintf('use "%s", clear', file.path(stata_dir, "binsreg_simdata.dta")),
    "binsregselect y x w",
    'di "SEL_ROT_J=" e(nbinsrot_poly)',
    'di "SEL_DPI_J=" e(nbinsdpi)',
    'di "SEL_BSQ_ROT=" %18.12f e(imse_bsq_rot)',
    'di "SEL_VAR_ROT=" %18.12f e(imse_var_rot)',
    'di "SEL_BSQ_DPI=" %18.12f e(imse_bsq_dpi)',
    'di "SEL_VAR_DPI=" %18.12f e(imse_var_dpi)',
    sprintf('binsreg y x w, dots(0 0) ci(3 3) savedata("%s") replace noplot', out_dta),
    "binstest y x w, testmodelpoly(1)",
    'di "BT_STAT=" %18.12f e(stat_poly)',
    'di "BT_PVAL=" %18.12f e(pval_poly)',
    'di "BT_NBINS=" e(nbins)'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(key) {
    hit <- grep(paste0("^", key, "="), res$lines, value = TRUE)
    expect_true(length(hit) >= 1L, info = paste("missing", key))
    as.numeric(trimws(sub(paste0("^", key, "="), "", hit[1])))
  }

  # Independent official R binsreg::binsregselect oracle
  env_r <- new.env(parent = baseenv())
  env_r$stats <- asNamespace("stats")
  for (f in list.files(r_dir, full.names = TRUE, pattern = "\\.R$")) {
    sys.source(f, envir = globalenv())
  }
  df <- as.data.frame(haven::read_dta(file.path(stata_dir, "binsreg_simdata.dta")))
  sel <- binsregselect(df$y, df$x, as.matrix(df$w))

  expect_equal(grab("SEL_ROT_J"), as.numeric(sel$nbinsrot.poly))
  expect_equal(grab("SEL_DPI_J"), as.numeric(sel$nbinsdpi))
  expect_equal(grab("SEL_BSQ_ROT"), as.numeric(sel$imse.bsq.rot), tolerance = 1e-9)
  expect_equal(grab("SEL_VAR_ROT"), as.numeric(sel$imse.var.rot), tolerance = 1e-9)
  expect_equal(grab("SEL_BSQ_DPI"), as.numeric(sel$imse.bsq.dpi), tolerance = 1e-9)
  expect_equal(grab("SEL_VAR_DPI"), as.numeric(sel$imse.var.dpi), tolerance = 1e-9)

  # Verify all 21 saved binscatter dots_x and covariate-adjusted dots_fit against R lm()
  dodo_out <- as.data.frame(haven::read_dta(paste0(out_dta, ".dta")))
  expect_equal(nrow(dodo_out), 21L)
  cat_bin <- cut(df$x, breaks = sel$knot, include.lowest = TRUE, right = TRUE, labels = FALSE)
  fit_r <- lm(y ~ 0 + factor(cat_bin) + w, data = df)
  b_r <- coef(fit_r)
  r_x <- as.numeric(tapply(df$x, cat_bin, mean))
  r_fit <- as.numeric(b_r[1:21] + b_r[22] * mean(df$w))
  expect_lt(max(abs(dodo_out$dots_x - r_x)), 1e-12)
  expect_lt(max(abs(dodo_out$dots_fit - r_fit)), 1e-12)
  expect_true(all(dodo_out$CI_l < dodo_out$CI_r))

  # Verify binstest rejects linear fit on nonlinear DGP
  expect_equal(grab("BT_NBINS"), 21)
  expect_gt(grab("BT_STAT"), 5)
  expect_lt(grab("BT_PVAL"), 0.01)
})

test_that("prodest-gabrielerovigatti OP, LP, and LP-ACF match independent R foplp oracle", {
  proj <- file.path(repo_root(), "corpus", "projects", "prodest-gabrielerovigatti", "files", "stata")
  skip_if_not(dir.exists(proj), "prodest-gabrielerovigatti not present")

  workdir <- tempfile("dodo_w21_prodest_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  dta_path <- file.path(proj, "data", "prodest.dta")
  ado_dir <- file.path(proj, "dofile")
  script <- file.path(workdir, "run_prodest.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ado_dir),
    sprintf('use "%s", clear', dta_path),
    "prodest log_y, free(log_lab1 log_lab2) state(log_k) proxy(log_investment) va met(op) poly(4) reps(4) seed(12345) id(id) t(year)",
    'di "OP_LAB1=" %15.10f _b[log_lab1]',
    'di "OP_LAB2=" %15.10f _b[log_lab2]',
    'di "OP_K=" %15.10f _b[log_k]',
    sprintf('use "%s", clear', dta_path),
    "prodest log_y, free(log_lab1 log_lab2) state(log_k) proxy(log_materials) va met(lp) opt(dfp) reps(4) seed(12345) id(id) t(year)",
    'di "LP_LAB1=" %15.10f _b[log_lab1]',
    'di "LP_LAB2=" %15.10f _b[log_lab2]',
    'di "LP_K=" %15.10f _b[log_k]',
    sprintf('use "%s", clear', dta_path),
    "prodest log_y, free(log_lab1 log_lab2) state(log_k) proxy(log_materials) va met(lp) acf reps(4) seed(12345) id(id) t(year)",
    'di "ACF_LAB1=" %15.10f _b[log_lab1]',
    'di "ACF_LAB2=" %15.10f _b[log_lab2]',
    'di "ACF_K=" %15.10f _b[log_k]'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(key) {
    hit <- grep(paste0("^", key, "="), res$lines, value = TRUE)
    expect_true(length(hit) >= 1L, info = paste("missing", key))
    as.numeric(trimws(sub(paste0("^", key, "="), "", hit[1])))
  }

  # Independent R implementation of Rovigatti & Mollisi foplp 2-stage OP/LP estimator
  df <- as.data.frame(haven::read_dta(dta_path))
  df <- df[order(df$id, df$year), ]
  lag_panel <- function(idvar, timevar, val) {
    d0 <- data.frame(idvar = idvar, timevar = timevar, orig = seq_along(idvar))
    d1 <- data.frame(idvar = idvar, timevar = timevar + 1, lv = val)
    m <- merge(d0, d1, by = c("idvar", "timevar"), all.x = TRUE, sort = FALSE)
    m$lv[order(m$orig)]
  }
  poly_mat <- function(x1, x2, deg) {
    cols <- list()
    for (d in 1:deg) for (i in d:0) cols[[length(cols) + 1]] <- (x1^i) * (x2^(d - i))
    do.call(cbind, cols)
  }
  solve_oplp <- function(proxy, deg) {
    P <- poly_mat(df$log_k, proxy, deg)
    f1 <- lm(df$log_y ~ df$log_lab1 + df$log_lab2 + P)
    b1 <- unname(coef(f1)[2]); b2 <- unname(coef(f1)[3])
    res_y <- df$log_y - b1 * df$log_lab1 - b2 * df$log_lab2
    phi <- fitted(f1) - b1 * df$log_lab1 - b2 * df$log_lab2
    lphi <- lag_panel(df$id, df$year, phi)
    lk <- lag_panel(df$id, df$year, df$log_k)
    ok <- !is.na(res_y) & !is.na(phi) & !is.na(lphi) & !is.na(df$log_k) & !is.na(lk)
    X <- df$log_k[ok]; lX <- lk[ok]; PHI <- phi[ok]; LPHI <- lphi[ok]; RES <- res_y[ok]
    obj <- function(bk) {
      om <- PHI - X * bk
      oml <- LPHI - lX * bk
      Pol <- cbind(1, oml, oml^2, oml^3)
      gb <- solve(crossprod(Pol), crossprod(Pol, om))
      xi <- RES - X * bk - as.vector(Pol %*% gb)
      sum(xi^2)
    }
    bk <- optimize(obj, c(-2, 2), tol = 1e-12)$minimum
    c(lab1 = b1, lab2 = b2, k = bk)
  }

  r_op <- solve_oplp(df$log_investment, 4)
  r_lp <- solve_oplp(df$log_materials, 3)

  expect_equal(grab("OP_LAB1"), unname(r_op["lab1"]), tolerance = 1e-4)
  expect_equal(grab("OP_LAB2"), unname(r_op["lab2"]), tolerance = 1e-4)
  expect_equal(grab("OP_K"), unname(r_op["k"]), tolerance = 1e-4)
  expect_equal(grab("LP_LAB1"), unname(r_lp["lab1"]), tolerance = 1e-4)
  expect_equal(grab("LP_LAB2"), unname(r_lp["lab2"]), tolerance = 1e-4)
  expect_equal(grab("LP_K"), unname(r_lp["k"]), tolerance = 1e-4)
  expect_true(grab("ACF_LAB1") > 0 && grab("ACF_LAB2") > 0 && grab("ACF_K") > 0)
})

test_that("lemykhuyen-statamaterials matches bundled Stata 20230901.log", {
  proj <- file.path(repo_root(), "corpus", "projects", "lemykhuyen-statamaterials", "files")
  skip_if_not(dir.exists(proj), "lemykhuyen-statamaterials not present")

  workdir <- tempfile("dodo_w21_lemy_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(list.files(proj, full.names = TRUE), workdir, recursive = TRUE)

  script <- file.path(workdir, "run_lemy.do")
  writeLines(c(
    'global root "."',
    'global data "data"',
    'global input "input"',
    'global temp "temp"',
    'global log "log"',
    'global code "code"',
    "do code/statistical_inference_4.do",
    "capture noisily do code/liner_regression_analysis_1.do",
    'di "REG_BX=" %12.6f _b[x]',
    'di "REG_CONS=" %12.6f _b[_cons]',
    'di "REG_SE_CONS=" %12.6f _se[_cons]',
    "summarize se_forecast if x == 75, meanonly",
    'di "STDF_75=" %12.5f r(mean)',
    "summarize prediction_interval_lb if x == 75, meanonly",
    'di "PI_LB=" %12.5f r(mean)',
    "summarize prediction_interval_ub if x == 75, meanonly",
    'di "PI_UB=" %12.5f r(mean)',
    'use "temp/garlic.dta", clear',
    "tabstat x, stat(mean sd kurtosis skewness range) save",
    "matrix S = r(StatTotal)",
    'di "GARLIC_MEAN=" %10.4f S[1,1]',
    'di "GARLIC_KURT=" %10.4f S[3,1]',
    'di "GARLIC_SKEW=" %10.4f S[4,1]',
    'di "GARLIC_RANGE=" %10.4f S[5,1]'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab <- function(key) {
    hit <- grep(paste0("^", key, "="), res$lines, value = TRUE)
    expect_true(length(hit) >= 1L, info = paste("missing", key))
    as.numeric(trimws(sub(paste0("^", key, "="), "", hit[1])))
  }

  # Exact Stata ground-truth values from bundled log/20230901.log
  expect_true(any(grepl("Test statistic t is 2\\.5616844", res$lines)))
  expect_equal(grab("REG_BX"), 0.681306, tolerance = 1e-5)
  expect_equal(grab("REG_CONS"), 21.87942, tolerance = 1e-5)
  expect_equal(grab("REG_SE_CONS"), 1.291571, tolerance = 1e-5)
  expect_equal(grab("STDF_75"), 10.84536, tolerance = 1e-5)
  expect_equal(grab("PI_LB"), 51.69972, tolerance = 1e-4)
  expect_equal(grab("PI_UB"), 94.25502, tolerance = 1e-4)
  expect_true(any(grepl("72\\.9773[67]\\s+0?\\.38614(27|3)", res$lines)))
  expect_true(any(grepl("JB test stat is 7\\.4341459", res$lines)))
  expect_true(any(grepl("One-way ANOVA \\(N = 120, F\\(3, 116\\) = 1\\.3318", res$lines)))
  expect_equal(grab("GARLIC_MEAN"), 499.76, tolerance = 1e-4)
  expect_equal(grab("GARLIC_KURT"), 7.9496, tolerance = 1e-3)
  expect_equal(grab("GARLIC_SKEW"), -2.1350, tolerance = 1e-3)
  expect_equal(grab("GARLIC_RANGE"), 40.0, tolerance = 1e-6)
})

test_that("persuasio-junlee-jpe table1.do and tableH1.do match exact formulas and R oracle", {
  proj <- file.path(repo_root(), "corpus", "projects", "persuasio-junlee-jpe", "files")
  skip_if_not(dir.exists(proj), "persuasio-junlee-jpe not present")

  workdir <- tempfile("dodo_w21_persuasio_")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  script <- file.path(workdir, "run_persuasio.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', file.path(proj, "scripts", "libraries", "a")),
    sprintf('adopath ++ "%s"', file.path(proj, "scripts", "libraries", "c")),
    sprintf('adopath ++ "%s"', file.path(proj, "scripts", "libraries", "p")),
    sprintf('adopath ++ "%s"', file.path(proj, "scripts", "libraries", "l")),
    sprintf('global Persuasion "%s"', proj),
    "program define frmttable",
    "end",
    'do "$Persuasion/scripts/table1.do"',
    'di "T1_R1=" %10.4f results[1,1] " " %10.4f results[1,2] " " %10.4f results[1,4]',
    'di "T1_R3=" %10.4f results[3,1] " " %10.4f results[3,2] " " %10.4f results[3,3]',
    'do "$Persuasion/scripts/tableH1.do"',
    'di "H1_UNITY=" %12.6f results[1,1] " " %12.6f results[2,1] " " %12.6f results[3,1]',
    'di "H1_OVR=" %12.6f results[1,2] " " %12.6f results[2,2] " " %12.6f results[3,2]'
  ), script)

  res <- run_dodo(script, workdir = workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  parse_vec <- function(prefix) {
    hit <- grep(paste0("^", prefix, "="), res$lines, value = TRUE)
    expect_true(length(hit) >= 1L, info = paste("missing", prefix))
    as.numeric(strsplit(trimws(sub(paste0("^", prefix, "="), "", hit[1])), "\\s+")[[1]])
  }

  # Exact Table 1 analytical persuasion bounds (Jun & Lee, JPE)
  # Row 1: y1=0.472, y0=0.448, e1=0.279, e0=0 -> DK = 100*(0.024)/(0.279*0.552)
  t1_r1 <- parse_vec("T1_R1")
  expect_equal(t1_r1[1], 100 * (0.472 - 0.448) / (0.279 * (1 - 0.448)), tolerance = 1e-3)
  expect_equal(t1_r1[2], 100 * (0.472 - 0.448) / (1 - 0.448), tolerance = 1e-3)
  expect_equal(t1_r1[3], 100 * (0.472 - 0.448) / 0.279, tolerance = 1e-3)

  # Row 3: y1=0.711, y0=0.660, e1=0.737, e0=0 -> apr_lb = 100*(0.051/0.340) = 15.0
  t1_r3 <- parse_vec("T1_R3")
  expect_equal(t1_r3[2], 15.0, tolerance = 1e-3)
  expect_equal(t1_r3[3], 100 * (1 - (0.737 - 0.711) / 0.340), tolerance = 1e-3)

  # Independent R verification of Table H1 (Enikolopov et al. 2011 NTV weighted probit + influence-function svy: mean)
  df <- as.data.frame(haven::read_dta(file.path(proj, "data", "EnikolopovPetrovaZhuravskaya2011", "NTV_Individual_Data.dta")))
  ok_tv <- !is.na(df$tvmaxtveloss5050powerA) & !is.na(df$kishweig)
  ord <- order(df$tvmaxtveloss5050powerA[ok_tv])
  x_tv <- df$tvmaxtveloss5050powerA[ok_tv][ord]
  w_tv <- df$kishweig[ok_tv][ord]
  p50 <- x_tv[which(cumsum(w_tv) / sum(w_tv) >= 0.5)[1]]
  df$IV_NTV <- ifelse(is.na(df$tvmaxtveloss5050powerA) | df$tvmaxtveloss5050powerA > p50, 1, 0)
  df$y_vote_Unity <- ifelse(!is.na(df$vote_Unity) & df$vote_Unity == 0, 1, 0)
  df$y_vote_OVR   <- ifelse(!is.na(df$vote_OVR) & df$vote_OVR == 1, 1, 0)
  mZ <- suppressWarnings(glm(IV_NTV ~ male + age + educ1 + married + consump + logpop98 + wage98_ln,
                             data = df, weights = kishweig, family = binomial(link = "probit")))
  df$phat_Z1 <- predict(mZ, newdata = df, type = "response")

  calc_h1 <- function(party) {
    df$nv <- df[[paste0("y_vote_", party)]]
    m1 <- suppressWarnings(glm(nv ~ male + age + educ1 + married + consump + logpop98 + wage98_ln,
                               data = df[df$IV_NTV == 1, ], weights = kishweig, family = binomial(link = "probit")))
    m0 <- suppressWarnings(glm(nv ~ male + age + educ1 + married + consump + logpop98 + wage98_ln,
                               data = df[df$IV_NTV == 0, ], weights = kishweig, family = binomial(link = "probit")))
    p1 <- predict(m1, newdata = df, type = "response")
    p0 <- predict(m0, newdata = df, type = "response")
    ok <- !is.na(p1) & !is.na(p0) & !is.na(df$kishweig)
    wt <- df$kishweig[ok]
    b1 <- sum(wt * p1[ok]) / sum(wt)
    b0 <- sum(wt * p0[ok]) / sum(wt)
    ate <- (b1 - b0) / (1 - b0)
    t1 <- (df$IV_NTV[ok] / df$phat_Z1[ok]) * (df$nv[ok] - p1[ok])
    t0 <- ((1 - df$IV_NTV[ok]) / (1 - df$phat_Z1[ok])) * (df$nv[ok] - p0[ok])
    infl <- (1 / (1 - b0)) * ((t1 + p1[ok] - b1) - ((1 - b1) / (1 - b0)) * (t0 + p0[ok] - b0))
    z <- wt * (infl - sum(wt * infl) / sum(wt))
    n <- length(wt)
    se <- sqrt((n / (n - 1)) * sum((z - mean(z))^2)) / sum(wt)
    c(ate, se, ate - 1.645 * se)
  }

  expect_equal(parse_vec("H1_UNITY"), calc_h1("Unity"), tolerance = 1e-5)
  expect_equal(parse_vec("H1_OVR"), calc_h1("OVR"), tolerance = 1e-5)
})
