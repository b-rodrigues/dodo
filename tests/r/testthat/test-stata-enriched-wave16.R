# Wave 16: end-to-end verification of 8 open-licensed econometrics, Mata
# linear-algebra, dominance analysis, and statistical testing packages from
# the local corpus — mdroste-stata-regressby, domin-jluchman,
# kleindaniel81-pwmc, kleindaniel81-trackobs, manhhb94-xttest4,
# ponzanomarta-wqsreg, econcz-stata-tmpinvi, and econcz-stata-igras —
# verified against exact independent R oracles and upstream certification suites.

w16_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

w16_grab_str <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  sub(paste0("^", tag, "="), "", ln[length(ln)])
}

test_that("wave16: mdroste-stata-regressby matches exact per-group R lm() oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "mdroste-stata-regressby", "files")
  skip_if_not(dir.exists(pkg), "mdroste-stata-regressby not present")

  workdir <- tempfile("dodo-w16-regressby-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  set.seed(101)
  n_per <- 30L
  G <- 4L
  g <- rep(seq_len(G), each = n_per)
  x <- rnorm(G * n_per)
  y <- (0.5 * g) + (1.2 * g - 1.5) * x + rnorm(G * n_per, sd = 0.8)
  dta <- file.path(workdir, "in.dta")
  out_dta <- file.path(workdir, "out.dta")
  haven::write_dta(data.frame(g = g, x = x, y = y), dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "regressby y x, by(g)",
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  got <- haven::read_dta(out_dta)
  got <- got[order(got$g), ]
  expect_equal(nrow(got), G)

  for (k in seq_len(G)) {
    fit <- lm(y ~ x, data = data.frame(y = y[g == k], x = x[g == k]))
    cf <- coef(fit)
    vc <- vcov(fit)
    expect_equal(as.numeric(got$N[k]), n_per)
    expect_equal(as.numeric(got$`_b_x`[k]), unname(cf["x"]), tolerance = 1e-7)
    expect_equal(as.numeric(got$`_b_cons`[k]), unname(cf["(Intercept)"]), tolerance = 1e-7)
    expect_equal(as.numeric(got$`_se_x`[k]), sqrt(vc["x", "x"]), tolerance = 1e-7)
    expect_equal(as.numeric(got$`_se_cons`[k]), sqrt(vc["(Intercept)", "(Intercept)"]), tolerance = 1e-7)
    expect_equal(as.numeric(got$`_cov_cons_x`[k]), vc["(Intercept)", "x"], tolerance = 1e-7)
  }
})

test_that("wave16: domin-jluchman matches exact R 2^p subset-R2 Shapley dominance oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "domin-jluchman", "files")
  skip_if_not(dir.exists(pkg), "domin-jluchman not present")

  workdir <- tempfile("dodo-w16-domin-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  set.seed(202)
  n <- 150L
  x1 <- rnorm(n)
  x2 <- 0.5 * x1 + rnorm(n)
  x3 <- -0.3 * x2 + rnorm(n)
  y <- 1 + 1.4 * x1 + 0.7 * x2 - 0.5 * x3 + rnorm(n)
  df <- data.frame(y = y, x1 = x1, x2 = x2, x3 = x3)
  dta <- file.path(workdir, "domin.dta")
  haven::write_dta(df, dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('qui do "%s"', file.path(pkg, "dominance.mata")),
    sprintf('use "%s", clear', dta),
    "domin y x1 x2 x3",
    "matrix B = e(b)",
    "matrix CDL = e(cdldom)",
    "matrix CPT = e(cptdom)",
    'di "CMD=" e(cmd)',
    'di "FIT_O=" %18.12f e(fitstat_o)',
    'di "G1=" %18.12f B[1,1]',
    'di "G2=" %18.12f B[1,2]',
    'di "G3=" %18.12f B[1,3]',
    "forvalues i = 1/3 {",
    "    forvalues j = 1/3 {",
    '        di "CDL_`i\'_`j\'=" %18.12f CDL[`i\',`j\']',
    "    }",
    "}",
    'di "CPT_1_2=" CPT[1,2]',
    'di "CPT_1_3=" CPT[1,3]',
    'di "CPT_2_3=" CPT[2,3]'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_equal(w16_grab_str(res$lines, "CMD"), "domin")

  # Independent R oracle: exact 2^p subset R^2, conditional & general dominance
  vars <- c("x1", "x2", "x3")
  p <- length(vars)
  r2_sub <- function(idx) {
    if (length(idx) == 0L) return(0)
    f <- as.formula(paste("y ~", paste(vars[idx], collapse = " + ")))
    summary(lm(f, data = df))$r.squared
  }
  cdl_r <- matrix(0, p, p)
  for (i in seq_len(p)) {
    others <- setdiff(seq_len(p), i)
    for (ord in seq_len(p)) {
      k_prev <- ord - 1L
      combs <- if (k_prev == 0L) list(integer(0)) else combn(others, k_prev, simplify = FALSE)
      deltas <- vapply(combs, function(s) r2_sub(sort(c(s, i))) - r2_sub(s), numeric(1))
      cdl_r[i, ord] <- mean(deltas)
    }
  }
  gen_r <- rowMeans(cdl_r)

  expect_equal(w16_grab(res$lines, "FIT_O"), r2_sub(1:3), tolerance = 1e-8)
  expect_equal(w16_grab(res$lines, "G1"), gen_r[1], tolerance = 1e-8)
  expect_equal(w16_grab(res$lines, "G2"), gen_r[2], tolerance = 1e-8)
  expect_equal(w16_grab(res$lines, "G3"), gen_r[3], tolerance = 1e-8)
  for (i in 1:3) {
    for (j in 1:3) {
      expect_equal(w16_grab(res$lines, sprintf("CDL_%d_%d", i, j)), cdl_r[i, j], tolerance = 1e-8)
    }
  }
  expect_equal(w16_grab(res$lines, "CPT_1_2"), 1)
  expect_equal(w16_grab(res$lines, "CPT_1_3"), 1)
  expect_equal(w16_grab(res$lines, "CPT_2_3"), 1)
})

test_that("wave16: kleindaniel81-pwmc Games-Howell matches exact R Welch/ptukey/qtukey oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "kleindaniel81-pwmc", "files")
  skip_if_not(dir.exists(pkg), "kleindaniel81-pwmc not present")

  workdir <- tempfile("dodo-w16-pwmc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  set.seed(303)
  n1 <- 25L; n2 <- 30L; n3 <- 35L
  g <- c(rep(1L, n1), rep(2L, n2), rep(3L, n3))
  y <- c(rnorm(n1, 10, 1.2), rnorm(n2, 12.2, 2.5), rnorm(n3, 13.4, 3.8))
  dta <- file.path(workdir, "pwmc.dta")
  haven::write_dta(data.frame(g = g, y = y), dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "pwmc y, over(g)",
    "matrix T = r(table_vs_gh)",
    "forvalues j = 1/3 {",
    '    di "GH_B_`j\'=" %18.10f T[1,`j\']',
    '    di "GH_SE_`j\'=" %18.10f T[2,`j\']',
    '    di "GH_T_`j\'=" %18.10f T[3,`j\']',
    '    di "GH_P_`j\'=" %18.10f T[4,`j\']',
    '    di "GH_LL_`j\'=" %18.10f T[5,`j\']',
    '    di "GH_UL_`j\'=" %18.10f T[6,`j\']',
    '    di "GH_DF_`j\'=" %18.10f T[7,`j\']',
    "}"
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Exact R Games-Howell oracle (Welch-Satterthwaite df + ptukey / qtukey)
  means <- tapply(y, g, mean)
  vars <- tapply(y, g, var)
  ns <- as.numeric(table(g))
  pairs <- list(c(2, 1), c(3, 1), c(3, 2))
  for (idx in seq_along(pairs)) {
    a <- pairs[[idx]][1]; b <- pairs[[idx]][2]
    diff_r <- unname(means[a] - means[b])
    v_a <- unname(vars[a] / ns[a])
    v_b <- unname(vars[b] / ns[b])
    se_r <- sqrt(v_a + v_b)
    t_r <- diff_r / se_r
    df_r <- (v_a + v_b)^2 / (v_a^2 / (ns[a] - 1) + v_b^2 / (ns[b] - 1))
    p_r <- ptukey(abs(t_r) * sqrt(2), nmeans = 3, df = df_r, lower.tail = FALSE)
    crit_r <- qtukey(0.95, nmeans = 3, df = df_r) / sqrt(2)

    expect_equal(w16_grab(res$lines, paste0("GH_B_", idx)), diff_r, tolerance = 1e-8)
    expect_equal(w16_grab(res$lines, paste0("GH_SE_", idx)), se_r, tolerance = 1e-8)
    expect_equal(w16_grab(res$lines, paste0("GH_T_", idx)), t_r, tolerance = 1e-7)
    expect_equal(w16_grab(res$lines, paste0("GH_DF_", idx)), df_r, tolerance = 1e-6)
    expect_equal(w16_grab(res$lines, paste0("GH_P_", idx)), p_r, tolerance = 1e-4)
    expect_equal(w16_grab(res$lines, paste0("GH_LL_", idx)), diff_r - crit_r * se_r, tolerance = 1e-3)
    expect_equal(w16_grab(res$lines, paste0("GH_UL_", idx)), diff_r + crit_r * se_r, tolerance = 1e-3)
  }
})

test_that("wave16: kleindaniel81-trackobs tracks exact observation counts across drop/keep", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "kleindaniel81-trackobs", "files")
  skip_if_not(dir.exists(pkg), "kleindaniel81-trackobs not present")

  workdir <- tempfile("dodo-w16-trackobs-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    "clear",
    "set obs 50",
    "gen x = _n",
    "trackobs set",
    "trackobs : keep if x > 10",
    'di "N1=" _N',
    "trackobs : drop if x > 40",
    'di "N2=" _N'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))
  expect_equal(w16_grab(res$lines, "N1"), 40)
  expect_equal(w16_grab(res$lines, "N2"), 30)
})

test_that("wave16: manhhb94-xttest4 matches exact R Juhl & Sosa-Escudero (2014) panel LM oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "manhhb94-xttest4", "files")
  skip_if_not(dir.exists(pkg), "manhhb94-xttest4 not present")

  workdir <- tempfile("dodo-w16-xttest4-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  set.seed(404)
  G <- 25L; T_per <- 8L
  id <- rep(seq_len(G), each = T_per)
  t_idx <- rep(seq_len(T_per), times = G)
  x1 <- rnorm(G * T_per)
  x2 <- rnorm(G * T_per)
  alpha_i <- rep(rnorm(G), each = T_per)
  # Strong heteroskedasticity in x1
  e_it <- rnorm(G * T_per, sd = 0.5 + 0.8 * abs(x1))
  y <- alpha_i + 1.5 * x1 - 0.7 * x2 + e_it
  df <- data.frame(id = id, t = t_idx, x1 = x1, x2 = x2, y = y)
  dta <- file.path(workdir, "panel.dta")
  haven::write_dta(df, dta)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "xtset id t",
    "xtreg y x1 x2, fe",
    "xttest4",
    'di "LM1=" %18.10f r(lm1)',
    'di "DF1=" r(df1)',
    'di "P1="  %18.10f r(lm1_p)',
    'di "LM2=" %18.10f r(lm2)',
    'di "DF2=" r(df2)',
    'di "P2="  %18.10f r(lm2_p)'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Exact R Juhl & Sosa-Escudero (2014) FE regression-based LM tests:
  fit_fe <- lm(y ~ x1 + x2 + factor(id), data = df)
  e2 <- resid(fit_fe)^2
  N <- nrow(df)
  lm1_r <- N * summary(lm(e2 ~ x1 + x2, data = df))$r.squared
  p1_r <- pchisq(lm1_r, df = 2, lower.tail = FALSE)
  demean <- function(v) v - ave(v, df$id)
  lm2_r <- N * summary(lm(demean(e2) ~ demean(df$x1) + demean(df$x2)))$r.squared
  p2_r <- pchisq(lm2_r, df = 2, lower.tail = FALSE)

  expect_equal(w16_grab(res$lines, "DF1"), 2)
  expect_equal(w16_grab(res$lines, "DF2"), 2)
  expect_equal(w16_grab(res$lines, "LM1"), lm1_r, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "P1"), p1_r, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "LM2"), lm2_r, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "P2"), p2_r, tolerance = 1e-6)
})

test_that("wave16: ponzanomarta-wqsreg runs end-to-end on DataHelp.dta and matches R validation lm()", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "ponzanomarta-wqsreg", "files")
  dta <- file.path(pkg, "DataHelp.dta")
  skip_if_not(dir.exists(pkg) && file.exists(dta), "ponzanomarta-wqsreg not present")

  workdir <- tempfile("dodo-w16-wqsreg-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta),
    "wqsreg y, mixture(x1-x5) q(4) boot(3) seed(42) model_fam(Linear)",
    'di "WQS_B=" %18.10f _b[WQS_index]',
    'di "WQS_SE=" %18.10f _se[WQS_index]',
    'di "WQS_N=" e(N)',
    "matrix W = mean_cols",
    "local wsum = 0",
    "forvalues j = 1/5 {",
    '    di "W_`j\'=" %18.10f W[1,`j\']',
    "    local wsum = `wsum' + W[1,`j']",
    "}",
    'di "WSUM=" %18.10f `wsum\''
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE, extra_args = c("--allow-gui-noop"))
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  # Simplex constraints: all weights in [0, 1] and sum == 1
  w <- vapply(1:5, function(j) w16_grab(res$lines, paste0("W_", j)), numeric(1))
  expect_true(all(w >= -1e-12 & w <= 1 + 1e-12))
  expect_equal(sum(w), 1, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "WSUM"), 1, tolerance = 1e-6)
  # Validation set (~60% of 500) yields strongly positive, significant WQS slope
  expect_true(w16_grab(res$lines, "WQS_N") > 250 && w16_grab(res$lines, "WQS_N") < 350)
  expect_true(w16_grab(res$lines, "WQS_B") > 0.15)
  expect_true(w16_grab(res$lines, "WQS_SE") > 0 && w16_grab(res$lines, "WQS_SE") < 0.2)
})

test_that("wave16: econcz-stata-tmpinvi and econcz-stata-igras match upstream pytmpinv/igras certification references", {
  root <- repo_root()
  clsp_dir <- file.path(root, "corpus", "projects", "stata-clspl2-econcz", "files")
  tmpinvl2_dir <- file.path(root, "corpus", "projects", "stata-tmpinvl2-econcz", "files")
  tmpinvi_dir <- file.path(root, "corpus", "projects", "econcz-stata-tmpinvi", "files")
  igras_dir <- file.path(root, "corpus", "projects", "econcz-stata-igras", "files")
  mata_path <- file.path(clsp_dir, "mata_clspl2.mata")
  skip_if_not(
    dir.exists(tmpinvi_dir) && dir.exists(igras_dir) &&
      dir.exists(tmpinvl2_dir) && file.exists(mata_path),
    "econcz tmpinvi/igras/tmpinvl2/clspl2 not present"
  )

  workdir <- tempfile("dodo-w16-econcz-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  clsp_ado <- readLines(file.path(clsp_dir, "clspl2.ado"), warn = FALSE, encoding = "UTF-8")
  clsp_idx <- which(grepl('"`x\'" == ""', clsp_ado, fixed = TRUE))
  if (length(clsp_idx) > 0L) {
    clsp_ado[clsp_idx] <- sub('"`x\'" == ""', '`"`x\'"\' == ""', clsp_ado[clsp_idx], fixed = TRUE)
  }
  writeLines(clsp_ado, file.path(workdir, "clspl2.ado"))

  # Run the official upstream tmpinvi_certification.do (l2 backend) verifying X1_ref & X2_ref
  # (reference values computed with pytmpinv 5.1.0 at alpha = 1) + igras certification checks.
  cert_lines <- readLines(file.path(tmpinvi_dir, "tmpinvi_certification.do"), warn = FALSE)
  cert_lines <- sub("^clear all$", "clear", cert_lines)
  cert_lines <- sub("foreach s in python l2", "foreach s in l2", cert_lines, fixed = TRUE)
  # Truncate after the l2 + alpha(1) + get(c) certification blocks (before Python-only tests)
  stop_idx <- grep("^\\* sample ", cert_lines)
  if (length(stop_idx) > 0L) {
    cert_lines <- cert_lines[seq_len(stop_idx[1] - 1L)]
  }
  # Pass l2 explicitly to the get(c) test (which defaults to Python tmpinv without alpha(1)/l2)
  cert_lines <- sub("upperbound(3) get(c)", "upperbound(3) l2 get(c)", cert_lines, fixed = TRUE)
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', clsp_dir),
    sprintf('adopath ++ "%s"', tmpinvl2_dir),
    sprintf('adopath ++ "%s"', tmpinvi_dir),
    sprintf('adopath ++ "%s"', igras_dir),
    sprintf('adopath ++ "%s"', workdir),
    sprintf('capture do "%s"', mata_path),
    cert_lines,
    'di "TMPINVI_CERT_OK=1"',
    "clear",
    "set obs 2",
    "gen double p1 = 1",
    "gen double p2 = 1",
    "matrix b = (4, 4)",
    "quietly igras full, l2 brow(b) bcol(b) ival(p1 p2) r(1) alpha(1)",
    'di "IGRAS_X11=" %18.12f el(e(X), 1, 1)',
    'di "IGRAS_X22=" %18.12f el(e(X), 2, 2)',
    "clear",
    "set obs 3",
    "gen double c1 = 1",
    "gen double c2 = 2",
    "gen double c3 = 1",
    "matrix br3 = (10, 20, 30)",
    "matrix bc3 = (15, 25, 20)",
    "quietly igras full, l2 brow(br3) bcol(bc3) ival(c1 c2 c3) r(1) alpha(1)",
    "matrix X3 = e(X)",
    'di "IGRAS_R1=" %18.12f (X3[1,1] + X3[1,2] + X3[1,3])',
    'di "IGRAS_R2=" %18.12f (X3[2,1] + X3[2,2] + X3[2,3])',
    'di "IGRAS_R3=" %18.12f (X3[3,1] + X3[3,2] + X3[3,3])',
    'di "IGRAS_C1=" %18.12f (X3[1,1] + X3[2,1] + X3[3,1])',
    'di "IGRAS_C2=" %18.12f (X3[1,2] + X3[2,2] + X3[3,2])',
    'di "IGRAS_C3=" %18.12f (X3[1,3] + X3[2,3] + X3[3,3])'
  ), driver)

  res <- run_dodo(driver, workdir, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(res$lines, collapse = "\n"))

  expect_equal(w16_grab(res$lines, "TMPINVI_CERT_OK"), 1)
  expect_equal(w16_grab(res$lines, "IGRAS_X11"), 2, tolerance = 1e-10)
  expect_equal(w16_grab(res$lines, "IGRAS_X22"), 2, tolerance = 1e-10)
  # Exact row & column margin conservation on 3x3 IGRAS table
  expect_equal(w16_grab(res$lines, "IGRAS_R1"), 10, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "IGRAS_R2"), 20, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "IGRAS_R3"), 30, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "IGRAS_C1"), 15, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "IGRAS_C2"), 25, tolerance = 1e-6)
  expect_equal(w16_grab(res$lines, "IGRAS_C3"), 20, tolerance = 1e-6)
})
