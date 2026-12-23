test_that("mi estimate Rubin's Rules + Barnard-Rubin df match exact closed-form equations on pre-imputed flong data", {
  # Build a deterministic pre-imputed flong dataset (_mi_m = 0, 1, 2, 3)
  set.seed(42)
  n <- 80
  x <- rnorm(n)
  y0 <- 2 + 1.5 * x + rnorm(n, sd = 0.5)
  # Create 3 distinct completed imputations
  y1 <- y0 + rnorm(n, sd = 0.15)
  y2 <- y0 + rnorm(n, sd = 0.15)
  y3 <- y0 + rnorm(n, sd = 0.15)

  mk <- function(m, yv) data.frame(`_mi_m` = m, `_mi_id` = seq_len(n), `_mi_miss` = 0L, x = x, y = yv, check.names = FALSE)
  flong <- rbind(mk(0L, y0), mk(1L, y1), mk(2L, y2), mk(3L, y3))

  tmp <- tempfile("dodo-mi-rubin-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(flong, file.path(tmp, "flong.dta"))

  s <- file.path(tmp, "rubin.do")
  writeLines(c(
    'use "flong.dta", clear',
    'mi estimate, post vartable: regress y x',
    'display "MI_M=" %18.0f e(M_mi)',
    'display "MI_N=" %18.0f e(N_mi)',
    'display "MI_B_X=" %18.10f _b[x]',
    'display "MI_SE_X=" %18.10f _se[x]',
    'display "MI_DF_X=" %18.10f e(df_mi)[1,1]',
    'display "MI_RVI_X=" %18.10f e(rvi_mi)[1,1]',
    'display "MI_FMI_X=" %18.10f e(fmi_mi)[1,1]'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }

  # Independent exact Rubin's Rules + Barnard-Rubin (1999) calculation
  fits <- list(lm(y1 ~ x), lm(y2 ~ x), lm(y3 ~ x))
  qs <- sapply(fits, function(f) unname(coef(f)["x"]))
  us <- sapply(fits, function(f) vcov(f)["x", "x"])
  M <- 3
  q_bar <- mean(qs)
  w_bar <- mean(us)
  b_var <- var(qs)
  t_var <- w_bar + (1 + 1 / M) * b_var
  rvi <- (1 + 1 / M) * b_var / w_bar
  nu_large <- (M - 1) * (1 + 1 / rvi)^2
  nu_c <- n - 2
  gamma <- (1 + 1 / M) * b_var / t_var
  nu_obs <- nu_c * (nu_c + 1) * (1 - gamma) / (nu_c + 3)
  nu_small <- 1 / (1 / nu_large + 1 / nu_obs)
  lam <- function(v) (v + 1) / (v + 3)
  fmi <- 1 - (lam(nu_small) / lam(nu_c)) * (w_bar / t_var)

  expect_equal(get_val(res$output, "MI_M"), 3)
  expect_equal(get_val(res$output, "MI_N"), n)
  expect_equal(get_val(res$output, "MI_B_X"), q_bar, tolerance = 1e-6)
  expect_equal(get_val(res$output, "MI_SE_X"), sqrt(t_var), tolerance = 1e-6)
  expect_equal(get_val(res$output, "MI_DF_X"), nu_small, tolerance = 1e-4)
  expect_equal(get_val(res$output, "MI_RVI_X"), rvi, tolerance = 1e-5)
  expect_equal(get_val(res$output, "MI_FMI_X"), fmi, tolerance = 1e-5)
})

test_that("mi-making-up corpus workflow (mi set wide, mi register, mi impute monotone, mi estimate) runs on sim_data.dta", {
  root <- repo_root()
  sim_dta <- file.path(root, "corpus", "projects", "mi-making-up", "files", "Stata", "sim_data.dta")
  skip_if_not(file.exists(sim_dta), "mi-making-up sim_data.dta not present")

  tmp <- tempfile("dodo-mi-morris-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  file.copy(sim_dta, file.path(tmp, "sim_data.dta"))

  # Mirrors tpmorris/MI-making-up/Stata/MI-not-making-up-data-sim.do for rep_id == 1
  s <- file.path(tmp, "morris_mi.do")
  writeLines(c(
    'use "sim_data.dta", clear',
    'keep if rep_id == 1',
    'expand 2, gen(miss)',
    'replace y = . if miss',
    'replace x = . if miss',
    'sort rep_id miss id',
    'set seed 12345',
    'mi set wide',
    'mi register imputed y x',
    'mi impute monotone (regress) y x = i.z, add(20)',
    'mi estimate, post vartable nimp(5): regress y x',
    'display "M5_B_X=" %18.6f _b[x]',
    'display "M5_SE_X=" %18.6f _se[x]',
    'display "M5_DF=" %18.6f e(df_mi)[1,1]',
    'display "M5_FMI=" %18.6f e(fmi_mi)[1,1]',
    'mi estimate, post vartable: regress y x z',
    'display "M20_M=" %18.0f e(M_mi)',
    'display "M20_B_X=" %18.6f _b[x]',
    'display "M20_B_Z=" %18.6f _b[z]',
    'display "M20_FMI_X=" %18.6f e(fmi_mi)[1,1]'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }
  expect_equal(get_val(res$output, "M20_M"), 20)
  # True data-generating slope of y on x is 0.5, z is 0, and 50% of rows are missing
  b_x <- get_val(res$output, "M20_B_X")
  b_z <- get_val(res$output, "M20_B_Z")
  fmi_x <- get_val(res$output, "M20_FMI_X")
  expect_true(b_x > 0.30 && b_x < 0.70, info = paste("b_x =", b_x))
  expect_true(abs(b_z) < 0.25, info = paste("b_z =", b_z))
  expect_true(fmi_x > 0.20 && fmi_x < 0.85, info = paste("fmi_x =", fmi_x))
})

test_that("mi impute pmm (donor validity), logit (binary 0/1), chained (FCS), and seed reproducibility work", {
  set.seed(101)
  n <- 120
  z <- rnorm(n)
  x <- 1 + 2 * z + rnorm(n, sd = 0.8)
  y_bin <- as.numeric(runif(n) < 1 / (1 + exp(-(0.5 * z + 0.5 * x - 0.5))))
  # Discrete observed values for pmm donor check
  y_disc <- round(3 * z + 10)
  x_miss <- x; x_miss[1:25] <- NA
  y_bin_miss <- y_bin; y_bin_miss[15:40] <- NA
  y_disc_miss <- y_disc; y_disc_miss[1:20] <- NA

  df <- data.frame(z = z, x = x_miss, yb = y_bin_miss, yd = y_disc_miss)
  tmp <- tempfile("dodo-mi-methods-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "in.dta"))

  s <- file.path(tmp, "methods.do")
  writeLines(c(
    'use "in.dta", clear',
    'set seed 777',
    'mi set wide',
    'mi register imputed x yb yd',
    'mi impute pmm yd z, add(3) knn(5)',
    'save "pmm_out.dta", replace',
    'use "in.dta", clear',
    'set seed 777',
    'mi set wide',
    'mi register imputed x yb yd',
    'mi impute pmm yd z, add(3) knn(5)',
    'save "pmm_out2.dta", replace',
    'use "in.dta", clear',
    'set seed 888',
    'mi set flong',
    'mi register imputed x yb',
    'mi impute chained (regress) x (logit) yb = z, add(4) burnin(5)',
    'save "chained_out.dta", replace',
    'mi estimate, post: regress x z',
    'display "CHAINED_B_Z=" %18.6f _b[z]'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # 1. PMM donor validity: every imputed value must belong to observed donor set
  pmm1 <- haven::read_dta(file.path(tmp, "pmm_out.dta"))
  pmm2 <- haven::read_dta(file.path(tmp, "pmm_out2.dta"))
  obs_donors <- unique(na.omit(df$yd))
  expect_true(all(pmm1$`_1_yd` %in% obs_donors))
  expect_true(all(pmm1$`_2_yd` %in% obs_donors))
  expect_true(all(pmm1$`_3_yd` %in% obs_donors))
  # 2. Exact determinism under set seed
  expect_identical(as.numeric(pmm1$`_1_yd`), as.numeric(pmm2$`_1_yd`))
  expect_identical(as.numeric(pmm1$`_2_yd`), as.numeric(pmm2$`_2_yd`))

  # 3. Chained FCS (flong): 5 * n rows (_mi_m = 0..4), binary yb in {0, 1}, slope on z ~ 2.0
  ch <- haven::read_dta(file.path(tmp, "chained_out.dta"))
  expect_identical(nrow(ch), as.integer(5L * n))
  ch_imp <- ch[ch$`_mi_m` > 0, ]
  expect_true(all(!is.na(ch_imp$x)))
  expect_true(all(ch_imp$yb %in% c(0, 1)))
  m <- regmatches(res$output, regexpr("CHAINED_B_Z=\\s*[-0-9.eE+]+", res$output, perl = TRUE))
  b_z <- as.numeric(sub("CHAINED_B_Z=\\s*", "", m, perl = TRUE))
  expect_true(b_z > 1.5 && b_z < 2.5, info = paste("b_z =", b_z))
})

test_that("MI statistical validation: MAR bias correction, 95% CI coverage, Stata estimates.dta distribution, and R mice equivalence", {
  get_val <- function(out, key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
    as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
  }

  # 1. MAR bias correction: missingness in y depends on observed auxiliary z (correlated with x & y).
  # Complete-case regress y x is biased; mi impute regress y x z recovers true marginal slope 2 + 1.5*0.8 = 3.2.
  set.seed(2026)
  n <- 1000
  x <- rnorm(n)
  z <- 0.8 * x + rnorm(n, sd = 0.6)
  y_full <- 1.0 + 2.0 * x + 1.5 * z + rnorm(n, sd = 1.0)
  p_miss <- 1 / (1 + exp(-(1.8 * z - 0.3)))
  y_obs <- ifelse(runif(n) < p_miss, NA_real_, y_full)

  tmp1 <- tempfile("dodo-mi-mar-")
  dir.create(tmp1, recursive = TRUE)
  on.exit(unlink(tmp1, recursive = TRUE), add = TRUE)
  haven::write_dta(data.frame(x = x, z = z, y = y_obs), file.path(tmp1, "mar.dta"))

  s1 <- file.path(tmp1, "mar.do")
  writeLines(c(
    'use "mar.dta", clear',
    'regress y x',
    'display "CC_B=" %18.6f _b[x]',
    'set seed 4242',
    'mi set wide',
    'mi register imputed y',
    'mi impute regress y x z, add(40)',
    'mi estimate, post: regress y x',
    'display "MI_B=" %18.6f _b[x]',
    'display "MI_SE=" %18.6f _se[x]',
    'display "MI_FMI=" %18.6f e(fmi_mi)[1,1]'
  ), s1)
  r1 <- run_dodo(s1, workdir = tmp1, quiet = FALSE)
  expect_identical(r1$status, 0L, info = r1$output)

  cc_b <- get_val(r1$output, "CC_B")
  mi_b <- get_val(r1$output, "MI_B")
  mi_fmi <- get_val(r1$output, "MI_FMI")
  true_marginal_b <- 3.2
  # MI dramatically reduces MAR bias relative to complete-case OLS
  expect_true(abs(mi_b - true_marginal_b) < 0.15, info = paste("mi_b =", mi_b, "cc_b =", cc_b))
  expect_true(abs(mi_b - true_marginal_b) < abs(cc_b - true_marginal_b), info = paste("mi_b =", mi_b, "cc_b =", cc_b))
  expect_true(mi_fmi > 0.15 && mi_fmi < 0.85, info = paste("mi_fmi =", mi_fmi))

  # 2. Monte Carlo 95% CI coverage & variance calibration across 35 independent MAR replications
  tmp2 <- tempfile("dodo-mi-cov-")
  dir.create(tmp2, recursive = TRUE)
  on.exit(unlink(tmp2, recursive = TRUE), add = TRUE)
  s2 <- file.path(tmp2, "cov.do")
  writeLines(c(
    'tempname h',
    'postfile `h\' est se df using "mc_res.dta", replace',
    'set seed 31415',
    'forvalues rep = 1/35 {',
    '    clear',
    '    quietly set obs 250',
    '    quietly gen x = rnormal()',
    '    quietly gen z = 0.7 * x + 0.7 * rnormal()',
    '    quietly gen y = 1 + 2.0 * x + 1.0 * z + rnormal()',
    '    quietly replace y = . if runiform() < 1 / (1 + exp(-(1.2 * z - 0.5)))',
    '    quietly mi set wide',
    '    quietly mi register imputed y',
    '    quietly mi impute regress y x z, add(10)',
    '    quietly mi estimate, post: regress y x z',
    '    post `h\' (_b[x]) (_se[x]) (e(df_mi)[1,1])',
    '}',
    'postclose `h\''
  ), s2)
  r2 <- run_dodo(s2, workdir = tmp2, quiet = TRUE)
  expect_identical(r2$status, 0L, info = r2$output)

  mc <- haven::read_dta(file.path(tmp2, "mc_res.dta"))
  expect_identical(nrow(mc), 35L)
  t_crit <- qt(0.975, df = mc$df)
  covered <- (mc$est - t_crit * mc$se <= 2.0) & (2.0 <= mc$est + t_crit * mc$se)
  cov_rate <- mean(covered)
  mean_est <- mean(mc$est)
  mean_se <- mean(mc$se)
  emp_sd <- sd(mc$est)
  expect_true(abs(mean_est - 2.0) < 0.08, info = paste("mean_est =", mean_est))
  expect_true(cov_rate >= 0.80 && cov_rate <= 1.00, info = paste("cov_rate =", cov_rate))
  expect_true(mean_se / emp_sd > 0.70 && mean_se / emp_sd < 1.35, info = paste("mean_se =", mean_se, "emp_sd =", emp_sd))

  # 3. Cross-check against Tim Morris's real Stata estimates.dta (mi-making-up, 800 Stata reps)
  root <- repo_root()
  sim_dta <- file.path(root, "corpus", "projects", "mi-making-up", "files", "Stata", "sim_data.dta")
  est_dta <- file.path(root, "corpus", "projects", "mi-making-up", "files", "Stata", "estimates.dta")
  if (file.exists(sim_dta) && file.exists(est_dta)) {
    tmp3 <- tempfile("dodo-mi-stata-")
    dir.create(tmp3, recursive = TRUE)
    on.exit(unlink(tmp3, recursive = TRUE), add = TRUE)
    file.copy(sim_dta, file.path(tmp3, "sim_data.dta"))

    s3 <- file.path(tmp3, "morris_15.do")
    writeLines(c(
      'tempname h',
      'postfile `h\' rep est se rvi fmi using "dodo_est.dta", replace',
      'set seed 2025',
      'forvalues i = 1/15 {',
      '    use "sim_data.dta", clear',
      '    keep if rep_id == `i\'',
      '    expand 2, gen(miss)',
      '    replace y = . if miss',
      '    replace x = . if miss',
      '    sort rep_id miss id',
      '    mi set wide',
      '    mi register imputed y x',
      '    mi impute monotone (regress) y x = i.z, add(20)',
      '    mi estimate, post vartable: regress y x',
      '    post `h\' (`i\') (_b[x]) (_se[x]) (e(rvi_mi)[1,1]) (e(fmi_mi)[1,1])',
      '}',
      'postclose `h\''
    ), s3)
    r3 <- run_dodo(s3, workdir = tmp3, quiet = TRUE)
    expect_identical(r3$status, 0L, info = r3$output)

    dodo_e <- haven::read_dta(file.path(tmp3, "dodo_est.dta"))
    stata_e <- haven::read_dta(est_dta)
    stata_x <- stata_e[stata_e$target == "x" & stata_e$nimps == 100, ]
    expect_equal(mean(dodo_e$est), mean(stata_x$est), tolerance = 0.05)
    expect_equal(mean(dodo_e$se), mean(stata_x$se), tolerance = 0.015)
    expect_equal(mean(dodo_e$fmi), mean(stata_x$fmi), tolerance = 0.12)
  }

  # 4. Large-M (M = 50) equivalence cross-check against R's mice::mice() + mice::pool()
  if (requireNamespace("mice", quietly = TRUE)) {
    set.seed(999)
    n4 <- 400
    z4 <- rnorm(n4)
    x4 <- 0.5 + 0.8 * z4 + rnorm(n4, sd = 0.8)
    y4 <- 1.0 + 1.5 * x4 - 0.7 * z4 + rnorm(n4, sd = 1.0)
    x4_m <- ifelse(runif(n4) < 1 / (1 + exp(-(0.8 * z4 - 1.2))), NA_real_, x4)
    y4_m <- ifelse(runif(n4) < 1 / (1 + exp(-(0.8 * z4 - 1.0))), NA_real_, y4)
    df4 <- data.frame(z = z4, x = x4_m, y = y4_m)

    # R mice (method = "norm" = Bayesian linear regression FCS, matching Stata chained regress)
    imp_r <- mice::mice(df4, m = 50, maxit = 10, method = "norm", seed = 999, printFlag = FALSE)
    pool_r <- summary(mice::pool(with(imp_r, lm(y ~ x + z))))
    r_est_x <- pool_r$estimate[pool_r$term == "x"]
    r_se_x <- pool_r$std.error[pool_r$term == "x"]
    r_est_z <- pool_r$estimate[pool_r$term == "z"]
    r_se_z <- pool_r$std.error[pool_r$term == "z"]

    tmp4 <- tempfile("dodo-mi-mice-")
    dir.create(tmp4, recursive = TRUE)
    on.exit(unlink(tmp4, recursive = TRUE), add = TRUE)
    haven::write_dta(df4, file.path(tmp4, "df4.dta"))

    s4 <- file.path(tmp4, "dodo_mice.do")
    writeLines(c(
      'use "df4.dta", clear',
      'set seed 999',
      'mi set wide',
      'mi register imputed x y',
      'mi impute chained (regress) x (regress) y = z, add(50) burnin(10)',
      'mi estimate, post: regress y x z',
      'display "D_EST_X=" %18.6f _b[x]',
      'display "D_SE_X=" %18.6f _se[x]',
      'display "D_EST_Z=" %18.6f _b[z]',
      'display "D_SE_Z=" %18.6f _se[z]'
    ), s4)
    r4 <- run_dodo(s4, workdir = tmp4, quiet = FALSE)
    expect_identical(r4$status, 0L, info = r4$output)

    expect_equal(get_val(r4$output, "D_EST_X"), r_est_x, tolerance = 0.08)
    expect_equal(get_val(r4$output, "D_SE_X"), r_se_x, tolerance = 0.03)
    expect_equal(get_val(r4$output, "D_EST_Z"), r_est_z, tolerance = 0.08)
    expect_equal(get_val(r4$output, "D_SE_Z"), r_se_z, tolerance = 0.03)
  }
})

test_that("mi convert round-trips wide <-> flong <-> mlong <-> wide preserving mi estimate", {
  tmp <- tempfile("dodo-mi-conv-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "convert.do")
  writeLines(c(
    'clear',
    'set seed 20260701',
    'set obs 150',
    'gen z = rnormal()',
    'gen x = 0.5 * z + rnormal()',
    'gen y = 1.0 + 2.0 * x - 1.0 * z + rnormal()',
    'replace x = . if runiform() < 0.25',
    'mi set wide',
    'mi register imputed x',
    'mi impute regress x y z, add(5) rseed(12345)',
    'mi estimate, post: regress y x z',
    'display "B_WIDE=" %18.10f _b[x]',
    'display "SE_WIDE=" %18.10f _se[x]',
    'mi convert flong',
    'mi query',
    'display "M_F=" r(M)',
    'display "N_F=" _N',
    'mi estimate, post: regress y x z',
    'display "B_FLONG=" %18.10f _b[x]',
    'display "SE_FLONG=" %18.10f _se[x]',
    'mi convert mlong',
    'mi query',
    'display "M_M=" r(M)',
    'mi estimate, post: regress y x z',
    'display "B_MLONG=" %18.10f _b[x]',
    'display "SE_MLONG=" %18.10f _se[x]',
    'mi convert wide',
    'mi query',
    'display "M_W=" r(M)',
    'display "N_W=" _N',
    'mi estimate, post: regress y x z',
    'display "B_WIDE2=" %18.10f _b[x]',
    'display "SE_WIDE2=" %18.10f _se[x]'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))

  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  b_wide <- get_val("B_WIDE")
  se_wide <- get_val("SE_WIDE")
  expect_equal(get_val("B_FLONG"), b_wide, tolerance = 1e-9)
  expect_equal(get_val("SE_FLONG"), se_wide, tolerance = 1e-9)
  expect_equal(get_val("B_MLONG"), b_wide, tolerance = 1e-9)
  expect_equal(get_val("SE_MLONG"), se_wide, tolerance = 1e-9)
  expect_equal(get_val("B_WIDE2"), b_wide, tolerance = 1e-9)
  expect_equal(get_val("SE_WIDE2"), se_wide, tolerance = 1e-9)
  expect_equal(get_val("M_F"), 5)
  expect_equal(get_val("N_F"), 150 * 6)
  expect_equal(get_val("N_W"), 150)
})

test_that("mi extract, mi test, and wide-mode mi passive work accurately", {
  tmp <- tempfile("dodo-mi-util-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "util.do")
  writeLines(c(
    'clear',
    'set seed 20260702',
    'set obs 200',
    'gen z = rnormal()',
    'gen x = 0.4 * z + rnormal()',
    'gen y = 1.0 + 1.5 * x - 0.8 * z + rnormal()',
    'replace x = . if runiform() < 0.25',
    'mi set wide',
    'mi register imputed x',
    'mi impute regress x y z, add(6) rseed(555)',
    'mi passive: gen x2 = x * 2',
    'mi estimate, post: regress y x2 z',
    'display "B_X2=" %18.10f _b[x2]',
    'mi estimate, post: regress y x z',
    'mi test x z',
    'display "MT_F=" %18.10f r(F)',
    'display "MT_DF=" r(df)',
    'display "MT_DFR=" %18.10f r(df_r)',
    'display "MT_P=" %18.10f r(p)',
    'display "MT_RVI=" %18.10f r(rvi)',
    'mi test x',
    'local t_x = _b[x] / _se[x]',
    'display "MT_F1=" %18.10f r(F)',
    'display "T2=" %18.10f (`t_x\' * `t_x\')',
    'mi extract 1',
    'count if missing(x)',
    'display "EXT_N=" _N',
    'display "EXT_MISS=" r(N)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))

  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("B_X2"), 0.75, tolerance = 0.2)
  expect_gt(get_val("MT_F"), 50)
  expect_equal(get_val("MT_DF"), 2)
  expect_gt(get_val("MT_DFR"), 10)
  expect_lt(get_val("MT_P"), 1e-6)
  expect_gte(get_val("MT_RVI"), 0)
  expect_equal(get_val("MT_F1"), get_val("T2"), tolerance = 1e-7)
  expect_equal(get_val("EXT_N"), 200)
  expect_equal(get_val("EXT_MISS"), 0)
})

test_that("mi impute ologit, mlogit, mvn, by(), mi xeq, and mi describe work accurately", {
  set.seed(20260730)
  n <- 320
  grp <- rep(c(0, 1), each = n / 2)
  z <- rnorm(n)
  # MVN bivariate (x1, x2) correlated with z and each other
  x1 <- 0.6 * z + rnorm(n)
  x2 <- 0.8 * x1 - 0.4 * z + rnorm(n)
  # Different slope by group for by(grp) test
  w <- ifelse(grp == 0, 1.0 + 2.0 * z, -1.0 - 2.0 * z) + rnorm(n, 0, 0.5)
  # Ordered 3-category variable driven by z
  lat <- 1.0 * z + rlogis(n)
  ord_y <- ifelse(lat < -0.5, 1, ifelse(lat < 0.8, 2, 3))
  # Nominal 3-category variable driven by z
  e1 <- 0.8 * z; e3 <- -0.8 * z; d <- 1 + exp(e1) + exp(e3)
  u <- runif(n)
  nom_y <- ifelse(u < exp(e1) / d, 1, ifelse(u < (exp(e1) + 1) / d, 2, 3))

  # Introduce MAR missingness
  x1[runif(n) < 0.25] <- NA_real_
  x2[runif(n) < 0.25] <- NA_real_
  w[runif(n) < 0.25] <- NA_real_
  ord_y[runif(n) < 0.20] <- NA_real_
  nom_y[runif(n) < 0.20] <- NA_real_

  df <- data.frame(grp = grp, z = z, x1 = x1, x2 = x2, w = w, ord_y = ord_y, nom_y = nom_y)
  tmp <- tempfile("dodo-mi-ext-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "mi_ext.dta"))

  s <- file.path(tmp, "test_mi_ext.do")
  writeLines(c(
    'use "mi_ext.dta", clear',
    'mi set wide',
    'mi register imputed x1 x2',
    'mi impute mvn x1 x2 = z, add(10) burnin(40) burnbetween(20) rseed(101)',
    'mi describe',
    'display "DESC_M=" r(M) " DESC_N=" r(N) " DESC_INC=" r(N_incomplete)',
    'mi estimate, post: regress x2 x1 z',
    'display "MVN_BX1=" %18.10f _b[x1]',
    'display "MVN_BZ=" %18.10f _b[z]',
    'mi xeq 1 2: count if missing(x1)',
    'display "XEQ_MISS=" r(N)',
    'use "mi_ext.dta", clear',
    'mi set wide',
    'mi register imputed w',
    'mi impute regress w z, add(8) by(grp) rseed(202)',
    'mi estimate, post: regress w z if grp==0',
    'display "BY0_BZ=" %18.10f _b[z]',
    'mi estimate, post: regress w z if grp==1',
    'display "BY1_BZ=" %18.10f _b[z]',
    'use "mi_ext.dta", clear',
    'mi set wide',
    'mi register imputed ord_y nom_y',
    'mi impute ologit ord_y z, add(5) rseed(303)',
    'mi estimate, post: ologit ord_y z',
    'display "OLOG_BZ=" %18.10f _b[z]',
    'use "mi_ext.dta", clear',
    'mi set wide',
    'mi register imputed nom_y',
    'mi impute mlogit nom_y z, add(5) rseed(404)',
    'mi estimate, post: mlogit nom_y z, baseoutcome(2)',
    'display "MLOG_1Z=" %18.10f _b[1:z]'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(get_val("DESC_M"), 10)
  expect_equal(get_val("DESC_N"), 320)
  expect_gt(get_val("DESC_INC"), 50)
  expect_equal(get_val("XEQ_MISS"), 0)
  # True x2 = 0.8*x1 - 0.4*z + eps
  expect_equal(get_val("MVN_BX1"), 0.8, tolerance = 0.25)
  expect_equal(get_val("MVN_BZ"), -0.4, tolerance = 0.25)
  # Subgroup imputation preserves opposite slopes (+2 vs -2)
  expect_equal(get_val("BY0_BZ"), 2.0, tolerance = 0.25)
  expect_equal(get_val("BY1_BZ"), -2.0, tolerance = 0.25)
  # ologit & mlogit imputation recover positive z effect
  expect_equal(get_val("OLOG_BZ"), 1.0, tolerance = 0.4)
  expect_equal(get_val("MLOG_1Z"), 0.8, tolerance = 0.45)
})

test_that("ipolate matches exact Stata linear interpolation, extrapolation, duplicate-x averaging, and by-groups", {
  tmp <- tempfile("dodo-ipolate-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  df_in <- data.frame(
    id = c(1, 1, 1, 1, 1, 2, 2, 2, 2),
    x = c(0, 1, 2, 3, 4, 1, 1, 2, 3),
    y = c(NA, 10, NA, 30, NA, 100, 200, NA, 250)
  )
  haven::write_dta(df_in, file.path(tmp, "ipol_in.dta"))
  s <- file.path(tmp, "test_ipolate.do")
  writeLines(c(
    'use "ipol_in.dta", clear',
    'bysort id: ipolate y x, gen(yi)',
    'bysort id: ipolate y x, gen(ye) epolate',
    'save "ipol.dta", replace'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  df <- haven::read_dta(file.path(tmp, "ipol.dta"))
  # Panel 1: knots (1,10), (3,30) -> x=0: NA/0, x=1: 10, x=2: 20, x=3: 30, x=4: NA/40
  expect_true(is.na(df$yi[1]))
  expect_equal(as.numeric(df$ye[1]), 0, tolerance = 1e-5)
  expect_equal(as.numeric(df$yi[3]), 20, tolerance = 1e-5)
  expect_true(is.na(df$yi[5]))
  expect_equal(as.numeric(df$ye[5]), 40, tolerance = 1e-5)
  # Panel 2: duplicate x=1 averaged to (100+200)/2 = 150; knot (3,250) -> x=2 interpolates to 200
  expect_equal(as.numeric(df$yi[8]), 200, tolerance = 1e-5)
})
