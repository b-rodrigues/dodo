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
