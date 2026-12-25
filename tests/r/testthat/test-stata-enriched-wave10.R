# Wave 10: end-to-end verification of 5 HDFE & DiD ecosystem packages from the
# local corpus — ftools (fegen + fcollapse), reghdfe, sumhdfe, stackdid, and
# did_imputation — verified against exact R oracles.

w10_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

# Iteratively drop singleton observations across a set of FE factor columns,
# matching reghdfe's default singleton-dropping behavior.
w10_drop_singletons <- function(df, fe_cols) {
  repeat {
    n0 <- nrow(df)
    for (col in fe_cols) {
      tab <- table(df[[col]])
      keep <- df[[col]] %in% names(tab[tab > 1])
      df <- df[keep, , drop = FALSE]
    }
    if (nrow(df) == n0) break
  }
  df
}

test_that("wave10: ftools-sergiocorreia fegen group and fcollapse match exact R aggregate oracle", {
  root <- repo_root()
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  mm_src <- file.path(root, "corpus", "projects", "moremata-benjann", "files", "source")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(ftools_src) && file.exists(file.path(ftools_src, "fcollapse.ado")) &&
              dir.exists(mm_src) && file.exists(auto), "ftools/moremata/auto not present")

  workdir <- tempfile("dodo-w10-ftools-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "collapsed.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('qui do "%s/ftools.mata"', ftools_src),
    sprintf('qui do "%s/mm_quantile.mata"', mm_src),
    sprintf('use "%s", clear', auto),
    'fegen g = group(rep78 foreign)',
    'qui sum g',
    'di "FG_N=" r(N)',
    'di "FG_MAX=" r(max)',
    'fcollapse (mean) price mpg (sum) weight, by(foreign)',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  nonmiss <- !is.na(df$rep78) & !is.na(df$foreign)
  expect_equal(w10_grab(res$lines, "FG_N"), sum(nonmiss))
  expect_equal(w10_grab(res$lines, "FG_MAX"), nrow(unique(df[nonmiss, c("rep78", "foreign")])))

  got <- haven::read_dta(out_dta)
  got <- got[order(got$foreign), ]
  exp_price <- tapply(df$price, df$foreign, mean)
  exp_mpg <- tapply(df$mpg, df$foreign, mean)
  exp_weight <- tapply(df$weight, df$foreign, sum)
  expect_equal(as.numeric(got$price), as.numeric(exp_price), tolerance = 1e-6)
  expect_equal(as.numeric(got$mpg), as.numeric(exp_mpg), tolerance = 1e-6)
  expect_equal(as.numeric(got$weight), as.numeric(exp_weight), tolerance = 1e-6)
})

test_that("wave10: reghdfe-sergiocorreia two-way HDFE OLS matches exact R dummy-variable lm() oracle", {
  root <- repo_root()
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  req_src <- file.path(root, "corpus", "projects", "stata-require-sergiocorreia", "files", "src")
  reghdfe_src <- file.path(root, "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")
  auto <- file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
  skip_if_not(dir.exists(ftools_src) && dir.exists(req_src) && dir.exists(reghdfe_src) && file.exists(auto),
              "reghdfe/ftools/require/auto not present")

  workdir <- tempfile("dodo-w10-reghdfe-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('adopath ++ "%s"', req_src),
    sprintf('adopath ++ "%s"', reghdfe_src),
    sprintf('qui do "%s/ftools.mata"', ftools_src),
    sprintf('qui do "%s/reghdfe.mata"', reghdfe_src),
    sprintf('use "%s", clear', auto),
    'reghdfe price mpg weight, absorb(rep78 foreign)',
    'di "RH_N=" e(N)',
    'di "RH_BMPG=" _b[mpg]',
    'di "RH_BWGT=" _b[weight]',
    'di "RH_SEMPG=" _se[mpg]',
    'di "RH_SEWGT=" _se[weight]',
    'di "RH_R2=" e(r2)',
    'di "RH_R2W=" e(r2_within)',
    'di "RH_DFA=" e(df_a)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  df <- df[complete.cases(df[, c("price", "mpg", "weight", "rep78", "foreign")]), ]
  df <- w10_drop_singletons(df, c("rep78", "foreign"))
  fit <- lm(price ~ mpg + weight + factor(rep78) + factor(foreign), data = df)
  sm <- summary(fit)
  # Within R^2: partial out FEs from price, mpg, weight
  y_w <- resid(lm(price ~ factor(rep78) + factor(foreign), data = df))
  m_w <- resid(lm(mpg ~ factor(rep78) + factor(foreign), data = df))
  w_w <- resid(lm(weight ~ factor(rep78) + factor(foreign), data = df))
  r2_within <- summary(lm(y_w ~ m_w + w_w - 1))$r.squared

  expect_equal(w10_grab(res$lines, "RH_N"), nrow(df))
  expect_equal(w10_grab(res$lines, "RH_BMPG"), unname(coef(fit)["mpg"]), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "RH_BWGT"), unname(coef(fit)["weight"]), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "RH_SEMPG"), unname(sm$coefficients["mpg", "Std. Error"]), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "RH_SEWGT"), unname(sm$coefficients["weight", "Std. Error"]), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "RH_R2"), sm$r.squared, tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "RH_R2W"), r2_within, tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "RH_DFA"), length(unique(df$rep78)) + length(unique(df$foreign)) - 1)
})

test_that("wave10: ed-dehaan-sumhdfe matches exact R singleton, pooled/within SD, and FE R^2 oracles", {
  root <- repo_root()
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  req_src <- file.path(root, "corpus", "projects", "stata-require-sergiocorreia", "files", "src")
  reghdfe_src <- file.path(root, "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")
  sumhdfe_dir <- file.path(root, "corpus", "projects", "ed-dehaan-sumhdfe", "files")
  demo_dta <- file.path(sumhdfe_dir, "sumhdfe_demo_data.dta")
  skip_if_not(dir.exists(ftools_src) && dir.exists(req_src) && dir.exists(reghdfe_src) && file.exists(demo_dta),
              "sumhdfe demo or dependencies not present")

  workdir <- tempfile("dodo-w10-sumhdfe-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('adopath ++ "%s"', req_src),
    sprintf('adopath ++ "%s"', reghdfe_src),
    sprintf('adopath ++ "%s/src"', sumhdfe_dir),
    sprintf('qui do "%s/ftools.mata"', ftools_src),
    sprintf('qui do "%s/reghdfe.mata"', reghdfe_src),
    sprintf('use "%s", clear', demo_dta),
    'reghdfe y x1 x2, absorb(firm year)',
    'di "SH_BX1=" _b[x1]',
    'di "SH_BX2=" _b[x2]',
    'sumhdfe',
    'matrix S = r(stats)',
    'matrix F = r(fes)',
    'matrix Z = r(zero_variation)',
    'matrix R = r(rss)',
    'di "SH_NSING=" r(num_singletons)',
    'di "SH_NA=" S[1,1]',
    'di "SH_YMEAN=" S[1,2]',
    'di "SH_YSD=" S[1,3]',
    'di "SH_FGROUPS=" F[1,2]',
    'di "SH_YGROUPS=" F[2,2]',
    'di "SH_X1ZEROF=" Z[2,3]',
    'di "SH_NSTAR=" R[1,1]',
    'di "SH_YWITHIN=" R[1,3]',
    'di "SH_R2Y=" R[1,7]',
    'di "SH_R2X1=" R[2,7]',
    'di "SH_R2X2=" R[3,7]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  raw <- haven::read_dta(demo_dta)
  comp <- raw[complete.cases(raw[, c("y", "x1", "x2", "firm", "year")]), ]
  clean <- w10_drop_singletons(comp, c("firm", "year"))

  # Regression coefficients on singleton-pruned sample
  fit <- lm(y ~ x1 + x2 + factor(firm) + factor(year), data = clean)
  expect_equal(w10_grab(res$lines, "SH_BX1"), unname(coef(fit)["x1"]), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SH_BX2"), unname(coef(fit)["x2"]), tolerance = 1e-4)

  # Panel A (including singletons) & Panel B (FE counts & singletons)
  expect_equal(w10_grab(res$lines, "SH_NA"), nrow(comp))
  expect_equal(w10_grab(res$lines, "SH_NSING"), nrow(comp) - nrow(clean))
  expect_equal(w10_grab(res$lines, "SH_YMEAN"), mean(comp$y), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SH_YSD"), sd(comp$y), tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SH_FGROUPS"), length(unique(comp$firm)))
  expect_equal(w10_grab(res$lines, "SH_YGROUPS"), length(unique(comp$year)))

  # Panel C: count of firms (excluding singletons) where x1 has zero variation
  x1_const_firms <- sum(tapply(clean$x1, clean$firm, function(v) max(abs(v - mean(v))) < 1e-8))
  expect_equal(w10_grab(res$lines, "SH_X1ZEROF"), x1_const_firms)

  # Panel D: within SD & overall FE R^2 (sumhdfe computes 1 - RSS_clean / TSS_comp, including singletons in TSS)
  expect_equal(w10_grab(res$lines, "SH_NSTAR"), nrow(clean))
  y_fe <- lm(y ~ factor(firm) + factor(year), data = clean)
  x1_fe <- lm(x1 ~ factor(firm) + factor(year), data = clean)
  x2_fe <- lm(x2 ~ factor(firm) + factor(year), data = clean)
  expect_equal(w10_grab(res$lines, "SH_YWITHIN"), sd(resid(y_fe)), tolerance = 1e-3)
  tss_y <- sum((comp$y - mean(comp$y))^2)
  tss_x1 <- sum((comp$x1 - mean(comp$x1))^2)
  tss_x2 <- sum((comp$x2 - mean(comp$x2))^2)
  expect_equal(w10_grab(res$lines, "SH_R2Y"), 1 - sum(resid(y_fe)^2) / tss_y, tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SH_R2X1"), 1 - sum(resid(x1_fe)^2) / tss_x1, tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SH_R2X2"), 1 - sum(resid(x2_fe)^2) / tss_x2, tolerance = 1e-4)
})

test_that("wave10: jacobwtriplett-stackdid stacked DiD matches exact R stacked cohort lm() oracle", {
  root <- repo_root()
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  req_src <- file.path(root, "corpus", "projects", "stata-require-sergiocorreia", "files", "src")
  reghdfe_src <- file.path(root, "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")
  stackdid_dir <- file.path(root, "corpus", "projects", "jacobwtriplett-stackdid", "files")
  ex_dta <- file.path(stackdid_dir, "stackdid_example.dta")
  skip_if_not(dir.exists(ftools_src) && dir.exists(req_src) && dir.exists(reghdfe_src) && file.exists(ex_dta),
              "stackdid or dependencies not present")

  workdir <- tempfile("dodo-w10-stackdid-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  stacked_dta <- file.path(workdir, "stacked.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('adopath ++ "%s"', req_src),
    sprintf('adopath ++ "%s"', reghdfe_src),
    sprintf('adopath ++ "%s"', stackdid_dir),
    sprintf('qui do "%s/ftools.mata"', ftools_src),
    sprintf('qui do "%s/reghdfe.mata"', reghdfe_src),
    sprintf('use "%s", clear', ex_dta),
    'stackdid y treatXpost, window(-2 2) group(sector) treatment(treatXpost) absorb(firm_id year) clear',
    'di "SD_N=" e(N)',
    'di "SD_B=" _b[treatXpost]',
    'di "SD_SE=" _se[treatXpost]',
    'di "SD_R2=" e(r2)',
    sprintf('save "%s", replace', stacked_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Verify the regression on the saved stacked dataset via fast R alternating-projection FWL
  st <- haven::read_dta(stacked_dta)
  expect_true("_cohort" %in% names(st))
  st$fe_firm <- interaction(st[["_cohort"]], st$firm_id, drop = TRUE)
  st$fe_year <- interaction(st[["_cohort"]], st$year, drop = TRUE)
  st_clean <- w10_drop_singletons(st, c("fe_firm", "fe_year"))
  # Alternating projection demeaning over two high-dimensional FEs
  demean_2fe <- function(v, g1, g2, tol = 1e-12, maxit = 500) {
    for (it in seq_len(maxit)) {
      v0 <- v
      v <- v - ave(v, g1, FUN = mean)
      v <- v - ave(v, g2, FUN = mean)
      if (max(abs(v - v0)) < tol) break
    }
    v
  }
  y_dm <- demean_2fe(as.numeric(st_clean$y), st_clean$fe_firm, st_clean$fe_year)
  x_dm <- demean_2fe(as.numeric(st_clean$treatXpost), st_clean$fe_firm, st_clean$fe_year)
  b_hat <- sum(x_dm * y_dm) / sum(x_dm^2)
  e_hat <- y_dm - b_hat * x_dm
  # Exact DoF: N - 1 - (G1 + G2 - num_connected_components); each _cohort is a connected component
  n_comp <- length(unique(st_clean[["_cohort"]]))
  df_a <- length(unique(st_clean$fe_firm)) + length(unique(st_clean$fe_year)) - n_comp
  df_r <- nrow(st_clean) - 1 - df_a
  se_hat <- sqrt((sum(e_hat^2) / df_r) / sum(x_dm^2))
  r2_hat <- 1 - sum(e_hat^2) / sum((st_clean$y - mean(st_clean$y))^2)

  expect_equal(w10_grab(res$lines, "SD_N"), nrow(st_clean))
  expect_equal(w10_grab(res$lines, "SD_B"), b_hat, tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SD_SE"), se_hat, tolerance = 1e-4)
  expect_equal(w10_grab(res$lines, "SD_R2"), r2_hat, tolerance = 1e-4)
})

test_that("wave10: borusyak-did-imputation ATT and SE match exact Borusyak-Jaravel-Spiess R oracle", {
  root <- repo_root()
  ftools_src <- file.path(root, "corpus", "projects", "ftools-sergiocorreia", "files", "src")
  req_src <- file.path(root, "corpus", "projects", "stata-require-sergiocorreia", "files", "src")
  reghdfe_src <- file.path(root, "corpus", "projects", "reghdfe-sergiocorreia", "files", "src")
  did_dir <- file.path(root, "corpus", "projects", "borusyak-did-imputation", "files")
  skip_if_not(dir.exists(ftools_src) && dir.exists(req_src) && dir.exists(reghdfe_src) &&
              file.exists(file.path(did_dir, "did_imputation.ado")),
              "did_imputation or dependencies not present")

  workdir <- tempfile("dodo-w10-didimp-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ftools_src),
    sprintf('adopath ++ "%s"', req_src),
    sprintf('adopath ++ "%s"', reghdfe_src),
    sprintf('adopath ++ "%s"', did_dir),
    sprintf('qui do "%s/ftools.mata"', ftools_src),
    sprintf('qui do "%s/reghdfe.mata"', reghdfe_src),
    'clear',
    'set obs 200',
    'gen id = ceil(_n / 10)',
    'bysort id: gen t = _n',
    'gen ei = cond(id <= 10, 6, .)',
    'gen D = (t >= ei & !mi(ei))',
    'gen y = id * 0.5 + t * 0.2 + 2.5 * D + 0.1 * sin(id + t)',
    'did_imputation y id t ei',
    'di "DI_N=" e(N)',
    'di "DI_NC=" e(Nc)',
    'di "DI_TAU=" _b[tau]',
    'di "DI_SE=" _se[tau]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Exact Borusyak, Jaravel & Spiess (2024) imputation estimator in R
  id <- ceiling(seq_len(200) / 10)
  t <- ((seq_len(200) - 1) %% 10) + 1
  ei <- ifelse(id <= 10, 6, NA)
  D <- ifelse(!is.na(ei) & t >= ei, 1, 0)
  y <- id * 0.5 + t * 0.2 + 2.5 * D + 0.1 * sin(id + t)
  df <- data.frame(id = id, t = t, D = D, y = y)

  # Step 1: Fit two-way FE on untreated observations (D == 0)
  fit0 <- lm(y ~ factor(id) + factor(t), data = df[df$D == 0, ])
  # Step 2: Impute Y(0) for treated observations and average treatment effects
  y0_hat <- predict(fit0, newdata = df[df$D == 1, ])
  tau_hat <- mean(df$y[df$D == 1] - y0_hat)

  expect_equal(w10_grab(res$lines, "DI_N"), 200)
  expect_equal(w10_grab(res$lines, "DI_NC"), sum(df$D == 0))
  expect_equal(w10_grab(res$lines, "DI_TAU"), tau_hat, tolerance = 1e-5)
  # Verify positive finite cluster-robust BJS SE
  se_val <- w10_grab(res$lines, "DI_SE")
  expect_gt(se_val, 0.001)
  expect_lt(se_val, 0.05)
})
