test_that("frames create/post/change/copy/drop/prefix work including MI-making-up schema", {
  tmp <- tempfile("dodo-frames-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "test_frames.do")
  writeLines(c(
    'clear',
    'set obs 20',
    'gen x = _n',
    'gen y = 2 * x + 1',
    'regress y x',
    'frame create estimates int(rep_id) str4(method) int(nimps) str3(target) float(est se df)',
    'frame post estimates (1) ("Full") (0) ("x") (_b[x]) (_se[x]) (`e(df_r)\')',
    'frame post estimates (2) ("MI") (5) ("x") (1.95) (0.05) (18)',
    'frame copy estimates est_backup',
    'frame estimates: count',
    'display "PREFIX_N=" r(N)',
    'pwf',
    'display "CUR_BEFORE=" r(currentframe)',
    'frame change estimates',
    'pwf',
    'display "CUR_AFTER=" r(currentframe)',
    'display "EST_N=" _N',
    'save "estimates_out.dta", replace',
    'cwf default',
    'display "DEF_N=" _N',
    'frame drop est_backup',
    'frame dir',
    'display "FRAMES=" r(frames)'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("PREFIX_N"), 2)
  expect_equal(get_val("EST_N"), 2)
  expect_equal(get_val("DEF_N"), 20)
  expect_true(grepl("CUR_BEFORE=default", out))
  expect_true(grepl("CUR_AFTER=estimates", out))
  expect_true(grepl("FRAMES=default estimates", out))

  est_df <- haven::read_dta(file.path(tmp, "estimates_out.dta"))
  expect_equal(nrow(est_df), 2L)
  expect_equal(as.integer(est_df$rep_id), c(1L, 2L))
  expect_equal(as.character(est_df$method), c("Full", "MI"))
  expect_equal(as.numeric(est_df$est), c(2.0, 1.95), tolerance = 1e-5)
})

test_that("bootstrap and vce(bootstrap) match OLS slope, SE calibration, and cluster inflation", {
  set.seed(20260720)
  # Clustered panel: 40 firms x 10 obs, strong intra-cluster correlation
  n_firms <- 40
  t_per <- 10
  firm <- rep(1:n_firms, each = t_per)
  u_firm <- rep(rnorm(n_firms, 0, 2.0), each = t_per)
  x_firm <- rep(rnorm(n_firms, 0, 1.0), each = t_per)
  x <- x_firm + rnorm(n_firms * t_per, 0, 0.5)
  y <- 1.0 + 2.5 * x + u_firm + rnorm(n_firms * t_per, 0, 0.5)
  df <- data.frame(firm = firm, x = x, y = y)

  ols_fit <- lm(y ~ x, data = df)
  ols_b <- coef(ols_fit)[["x"]]
  ols_se <- summary(ols_fit)$coefficients["x", "Std. Error"]

  tmp <- tempfile("dodo-boot-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "boot.dta"))

  s <- file.path(tmp, "test_boot.do")
  writeLines(c(
    'use "boot.dta", clear',
    'bootstrap, reps(200) seed(12345) nodots: regress y x',
    'display "BS_B=" %18.10f _b[x]',
    'display "BS_SE=" %18.10f _se[x]',
    'display "BS_REPS=" e(N_reps)',
    'regress y x, vce(bootstrap, reps(200) cluster(firm) seed(12345))',
    'display "CL_B=" %18.10f _b[x]',
    'display "CL_SE=" %18.10f _se[x]',
    'display "CL_G=" e(N_clust)',
    'bootstrap m=r(mean) sd_y=r(sd), reps(120) seed(99) nodots: summarize y',
    'display "SUM_M=" %18.10f _b[m]',
    'display "SUM_M_SE=" %18.10f _se[m]'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(get_val("BS_B"), ols_b, tolerance = 1e-8)
  expect_equal(get_val("BS_REPS"), 200)
  # IID bootstrap SE should be close to OLS SE
  expect_equal(get_val("BS_SE"), ols_se, tolerance = 0.08)
  # Cluster bootstrap SE must be substantially larger than IID bootstrap SE
  expect_equal(get_val("CL_B"), ols_b, tolerance = 1e-8)
  expect_equal(get_val("CL_G"), 40)
  expect_gt(get_val("CL_SE"), get_val("BS_SE") * 1.3)
  # Custom exp_list bootstrap of summarize y
  expect_equal(get_val("SUM_M"), mean(df$y), tolerance = 1e-6)
  expect_equal(get_val("SUM_M_SE"), sd(df$y) / sqrt(nrow(df)), tolerance = 0.08)
})

test_that("simulate runs Monte Carlo program and produces calibrated sampling distribution", {
  tmp <- tempfile("dodo-sim-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "test_sim.do")
  writeLines(c(
    'program define mc_ols, rclass',
    '    clear',
    '    set obs 100',
    '    gen x = rnormal()',
    '    gen y = 1.0 + 3.0 * x + rnormal()',
    '    regress y x',
    '    return scalar b_x = _b[x]',
    '    return scalar se_x = _se[x]',
    'end',
    'simulate b=r(b_x) se=r(se_x), reps(120) seed(20260721) nodots: mc_ols',
    'display "SIM_N=" _N',
    'display "SIM_REPS=" r(N_reps)',
    'summarize b',
    'display "MEAN_B=" %18.10f r(mean)',
    'display "SD_B=" %18.10f r(sd)',
    'summarize se',
    'display "MEAN_SE=" %18.10f r(mean)'
  ), s)

  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(get_val("SIM_N"), 120)
  expect_equal(get_val("SIM_REPS"), 120)
  # True beta = 3.0, theoretical SE ≈ 1/sqrt(100) = 0.10
  expect_equal(get_val("MEAN_B"), 3.0, tolerance = 0.04)
  expect_equal(get_val("MEAN_SE"), 0.10, tolerance = 0.015)
  expect_equal(get_val("SD_B"), get_val("MEAN_SE"), tolerance = 0.03)
})
