# Independent R oracle cross-checks for Stata 19 [XT] models.
#
# Each test executes BOTH Dodo and an independent R reference implementation
# live on the exact Stata 19 manual dataset and asserts numerical agreement.
# Only models where R and Stata 19 match on the exact specification and run
# quickly (< 2s each in R) are included here.

suppressPackageStartupMessages(library(survival))

read_xt_dta <- function(name) {
  haven::read_dta(manual_data_path(name))
}

expect_dodo_vs_r <- function(res, tag, r_val, tol, label = tag) {
  got <- manual_num(res, tag)
  exp_val <- as.numeric(r_val)
  expect_true(
    is.finite(got) && is.finite(exp_val) && abs(got - exp_val) <= tol,
    info = sprintf(
      "%s mismatch: dodo=%s, R=%s, diff=%s (tol=%s)\n--- Dodo output ---\n%s",
      label, format(got, digits = 10), format(exp_val, digits = 10),
      format(abs(got - exp_val), digits = 4), format(tol), res$output
    )
  )
}

test_that("R oracle: xtreg fe on nlswork matches within-demeaned lm", {
  d <- read_xt_dta("nlswork")
  vars <- c("idcode", "year", "ln_wage", "age", "ttl_exp", "tenure", "not_smsa", "south")
  cc <- d[stats::complete.cases(d[, vars]), vars]
  id <- as.character(cc$idcode)
  y <- as.numeric(cc$ln_wage)
  X <- cbind(
    age = as.numeric(cc$age),
    age2 = as.numeric(cc$age)^2,
    ttl_exp = as.numeric(cc$ttl_exp),
    ttl2 = as.numeric(cc$ttl_exp)^2,
    tenure = as.numeric(cc$tenure),
    ten2 = as.numeric(cc$tenure)^2,
    not_smsa = as.numeric(cc$not_smsa),
    south = as.numeric(cc$south)
  )
  demean <- function(v) v - ave(v, id, FUN = mean)
  y_dm <- demean(y)
  X_dm <- apply(X, 2, demean)
  fit <- stats::lm(y_dm ~ 0 + X_dm)
  names(fit$coefficients) <- colnames(X)
  N <- nrow(cc)
  N_g <- length(unique(id))
  k <- ncol(X)
  df_e <- N - N_g - k
  rss <- sum(stats::resid(fit)^2)
  sigma_e <- sqrt(rss / df_e)
  r2_w <- 1 - rss / sum(y_dm^2)
  se_scale <- sqrt(stats::df.residual(fit) / df_e)
  b_r <- stats::coef(fit)
  se_r <- stats::summary.lm(fit)$coefficients[, "Std. Error"] * se_scale

  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtset idcode year",
      "xtreg ln_w age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure not_smsa south, fe",
      'display "N=" e(N)',
      'display "NG=" e(N_g)',
      'display "SIGMAE=" %16.10f e(sigma_e)',
      'display "R2W=" %16.10f e(r2_w)',
      'display "B_age=" %16.10f _b[age]',
      'display "B_age2=" %16.10f _b[c.age#c.age]',
      'display "B_ttl=" %16.10f _b[ttl_exp]',
      'display "B_ttl2=" %16.10f _b[c.ttl_exp#c.ttl_exp]',
      'display "B_ten=" %16.10f _b[tenure]',
      'display "B_ten2=" %16.10f _b[c.tenure#c.tenure]',
      'display "B_nsmsa=" %16.10f _b[not_smsa]',
      'display "B_south=" %16.10f _b[south]',
      'display "SE_age=" %16.10f _se[age]',
      'display "SE_age2=" %16.10f _se[c.age#c.age]',
      'display "SE_ttl=" %16.10f _se[ttl_exp]',
      'display "SE_ttl2=" %16.10f _se[c.ttl_exp#c.ttl_exp]',
      'display "SE_ten=" %16.10f _se[tenure]',
      'display "SE_ten2=" %16.10f _se[c.tenure#c.tenure]',
      'display "SE_nsmsa=" %16.10f _se[not_smsa]',
      'display "SE_south=" %16.10f _se[south]'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_dodo_vs_r(res, "N", N, 0)
  expect_dodo_vs_r(res, "NG", N_g, 0)
  expect_dodo_vs_r(res, "SIGMAE", sigma_e, 1e-5)
  expect_dodo_vs_r(res, "R2W", r2_w, 1e-5)
  b_tags <- c("B_age", "B_age2", "B_ttl", "B_ttl2", "B_ten", "B_ten2", "B_nsmsa", "B_south")
  se_tags <- c("SE_age", "SE_age2", "SE_ttl", "SE_ttl2", "SE_ten", "SE_ten2", "SE_nsmsa", "SE_south")
  for (i in seq_along(b_tags)) {
    expect_dodo_vs_r(res, b_tags[[i]], b_r[[i]], 1e-5)
    expect_dodo_vs_r(res, se_tags[[i]], se_r[[i]], 1e-5)
  }
})

test_that("R oracle: xtreg be on nlswork matches panel-means lm", {
  d <- read_xt_dta("nlswork")
  vars <- c("idcode", "year", "ln_wage", "grade", "age", "ttl_exp", "tenure", "race", "not_smsa", "south")
  cc <- d[stats::complete.cases(d[, vars]), vars]
  df <- data.frame(
    idcode = as.numeric(cc$idcode),
    ln_wage = as.numeric(cc$ln_wage),
    grade = as.numeric(cc$grade),
    age = as.numeric(cc$age),
    age2 = as.numeric(cc$age)^2,
    ttl_exp = as.numeric(cc$ttl_exp),
    ttl2 = as.numeric(cc$ttl_exp)^2,
    tenure = as.numeric(cc$tenure),
    ten2 = as.numeric(cc$tenure)^2,
    race2 = as.numeric(cc$race == 2),
    not_smsa = as.numeric(cc$not_smsa),
    south = as.numeric(cc$south)
  )
  pm <- stats::aggregate(. ~ idcode, data = df, FUN = mean)
  fit <- stats::lm(
    ln_wage ~ grade + age + age2 + ttl_exp + ttl2 + tenure + ten2 + race2 + not_smsa + south,
    data = pm
  )
  sf <- summary(fit)
  coef_tab <- sf$coefficients
  order_idx <- c(2:11, 1L)

  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtset idcode year",
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, be",
      'display "NG=" e(N_g)',
      'display "R2B=" %16.10f e(r2_b)',
      'display "FSTAT=" %16.10f e(F)',
      'display "B_grade=" %16.10f _b[grade]',
      'display "B_age=" %16.10f _b[age]',
      'display "B_age2=" %16.10f _b[c.age#c.age]',
      'display "B_ttl=" %16.10f _b[ttl_exp]',
      'display "B_ttl2=" %16.10f _b[c.ttl_exp#c.ttl_exp]',
      'display "B_ten=" %16.10f _b[tenure]',
      'display "B_ten2=" %16.10f _b[c.tenure#c.tenure]',
      'display "B_race2=" %16.10f _b[2.race]',
      'display "B_nsmsa=" %16.10f _b[not_smsa]',
      'display "B_south=" %16.10f _b[south]',
      'display "B_cons=" %16.10f _b[_cons]',
      'display "SE_grade=" %16.10f _se[grade]',
      'display "SE_age=" %16.10f _se[age]',
      'display "SE_age2=" %16.10f _se[c.age#c.age]',
      'display "SE_ttl=" %16.10f _se[ttl_exp]',
      'display "SE_ttl2=" %16.10f _se[c.ttl_exp#c.ttl_exp]',
      'display "SE_ten=" %16.10f _se[tenure]',
      'display "SE_ten2=" %16.10f _se[c.tenure#c.tenure]',
      'display "SE_race2=" %16.10f _se[2.race]',
      'display "SE_nsmsa=" %16.10f _se[not_smsa]',
      'display "SE_south=" %16.10f _se[south]',
      'display "SE_cons=" %16.10f _se[_cons]'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_dodo_vs_r(res, "NG", nrow(pm), 0)
  expect_dodo_vs_r(res, "R2B", sf$r.squared, 1e-5)
  expect_dodo_vs_r(res, "FSTAT", sf$fstatistic[["value"]], 1e-5)
  b_tags <- c("B_grade", "B_age", "B_age2", "B_ttl", "B_ttl2", "B_ten", "B_ten2", "B_race2", "B_nsmsa", "B_south", "B_cons")
  se_tags <- c("SE_grade", "SE_age", "SE_age2", "SE_ttl", "SE_ttl2", "SE_ten", "SE_ten2", "SE_race2", "SE_nsmsa", "SE_south", "SE_cons")
  for (i in seq_along(order_idx)) {
    row <- order_idx[[i]]
    expect_dodo_vs_r(res, b_tags[[i]], coef_tab[row, "Estimate"], 1e-5)
    expect_dodo_vs_r(res, se_tags[[i]], coef_tab[row, "Std. Error"], 1e-5)
  }
})

test_that("R oracle: xtreg mle on nlswork matches lme4::lmer(REML = FALSE)", {
  d <- read_xt_dta("nlswork")
  vars <- c("idcode", "year", "ln_wage", "grade", "age", "ttl_exp", "tenure", "race", "not_smsa", "south")
  cc <- d[stats::complete.cases(d[, vars]), vars]
  df <- data.frame(
    idcode = factor(as.numeric(cc$idcode)),
    ln_wage = as.numeric(cc$ln_wage),
    grade = as.numeric(cc$grade),
    age = as.numeric(cc$age),
    age2 = as.numeric(cc$age)^2,
    ttl_exp = as.numeric(cc$ttl_exp),
    ttl2 = as.numeric(cc$ttl_exp)^2,
    tenure = as.numeric(cc$tenure),
    ten2 = as.numeric(cc$tenure)^2,
    race2 = as.numeric(cc$race == 2),
    not_smsa = as.numeric(cc$not_smsa),
    south = as.numeric(cc$south)
  )
  m <- lme4::lmer(
    ln_wage ~ grade + age + age2 + ttl_exp + ttl2 + tenure + ten2 + race2 + not_smsa + south + (1 | idcode),
    data = df, REML = FALSE
  )
  coef_tab <- summary(m)$coefficients
  vc <- as.data.frame(lme4::VarCorr(m))
  sigma_u_r <- vc$sdcor[vc$grp == "idcode"]
  sigma_e_r <- vc$sdcor[vc$grp == "Residual"]
  order_idx <- c(2:11, 1L)

  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtset idcode year",
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, mle",
      'display "LL=" %16.8f e(ll)',
      'display "SIGMAU=" %16.10f e(sigma_u)',
      'display "SIGMAE=" %16.10f e(sigma_e)',
      'display "B_grade=" %16.10f _b[grade]',
      'display "B_age=" %16.10f _b[age]',
      'display "B_age2=" %16.10f _b[c.age#c.age]',
      'display "B_ttl=" %16.10f _b[ttl_exp]',
      'display "B_ttl2=" %16.10f _b[c.ttl_exp#c.ttl_exp]',
      'display "B_ten=" %16.10f _b[tenure]',
      'display "B_ten2=" %16.10f _b[c.tenure#c.tenure]',
      'display "B_race2=" %16.10f _b[2.race]',
      'display "B_nsmsa=" %16.10f _b[not_smsa]',
      'display "B_south=" %16.10f _b[south]',
      'display "B_cons=" %16.10f _b[_cons]',
      'display "SE_grade=" %16.10f _se[grade]',
      'display "SE_age=" %16.10f _se[age]',
      'display "SE_age2=" %16.10f _se[c.age#c.age]',
      'display "SE_ttl=" %16.10f _se[ttl_exp]',
      'display "SE_ttl2=" %16.10f _se[c.ttl_exp#c.ttl_exp]',
      'display "SE_ten=" %16.10f _se[tenure]',
      'display "SE_ten2=" %16.10f _se[c.tenure#c.tenure]',
      'display "SE_race2=" %16.10f _se[2.race]',
      'display "SE_nsmsa=" %16.10f _se[not_smsa]',
      'display "SE_south=" %16.10f _se[south]',
      'display "SE_cons=" %16.10f _se[_cons]'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_dodo_vs_r(res, "LL", as.numeric(stats::logLik(m)), 1e-4)
  expect_dodo_vs_r(res, "SIGMAU", sigma_u_r, 1e-4)
  expect_dodo_vs_r(res, "SIGMAE", sigma_e_r, 1e-4)
  b_tags <- c("B_grade", "B_age", "B_age2", "B_ttl", "B_ttl2", "B_ten", "B_ten2", "B_race2", "B_nsmsa", "B_south", "B_cons")
  se_tags <- c("SE_grade", "SE_age", "SE_age2", "SE_ttl", "SE_ttl2", "SE_ten", "SE_ten2", "SE_race2", "SE_nsmsa", "SE_south", "SE_cons")
  for (i in seq_along(order_idx)) {
    row <- order_idx[[i]]
    expect_dodo_vs_r(res, b_tags[[i]], coef_tab[row, "Estimate"], 1e-4)
    expect_dodo_vs_r(res, se_tags[[i]], coef_tab[row, "Std. Error"], 1e-4)
  }
})

test_that("R oracle: xtlogit fe on union matches survival::clogit(method = 'exact')", {
  d <- read_xt_dta("union")
  vars <- c("idcode", "year", "union", "age", "grade", "not_smsa", "south")
  cc <- d[stats::complete.cases(d[, vars]), vars]
  df <- data.frame(
    idcode = as.numeric(cc$idcode),
    union = as.numeric(cc$union),
    age = as.numeric(cc$age),
    grade = as.numeric(cc$grade),
    not_smsa = as.numeric(cc$not_smsa),
    south = as.numeric(cc$south),
    year = as.numeric(cc$year)
  )
  m <- survival::clogit(
    union ~ age + grade + not_smsa + south + year + south:year + survival::strata(idcode),
    data = df, method = "exact"
  )
  sm <- summary(m)$coefficients
  r_names <- c("age", "grade", "not_smsa", "south", "year", "south:year")

  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "xtset idcode year",
      "xtlogit union age grade i.not_smsa south##c.year, fe",
      'display "LL=" %16.8f e(ll)',
      'display "B_age=" %16.10f _b[age]',
      'display "B_grade=" %16.10f _b[grade]',
      'display "B_nsmsa=" %16.10f _b[1.not_smsa]',
      'display "B_south=" %16.10f _b[1.south]',
      'display "B_year=" %16.10f _b[year]',
      'display "B_sy=" %16.10f _b[1.south#c.year]',
      'display "SE_age=" %16.10f _se[age]',
      'display "SE_grade=" %16.10f _se[grade]',
      'display "SE_nsmsa=" %16.10f _se[1.not_smsa]',
      'display "SE_south=" %16.10f _se[1.south]',
      'display "SE_year=" %16.10f _se[year]',
      'display "SE_sy=" %16.10f _se[1.south#c.year]'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_dodo_vs_r(res, "LL", m$loglik[[2]], 1e-4)
  b_tags <- c("B_age", "B_grade", "B_nsmsa", "B_south", "B_year", "B_sy")
  se_tags <- c("SE_age", "SE_grade", "SE_nsmsa", "SE_south", "SE_year", "SE_sy")
  for (i in seq_along(r_names)) {
    nm <- r_names[[i]]
    expect_dodo_vs_r(res, b_tags[[i]], sm[nm, "coef"], 1e-4)
    expect_dodo_vs_r(res, se_tags[[i]], sm[nm, "se(coef)"], 1e-4)
  }
})

test_that("R oracle: xtologit and xtoprobit on tvsfpors match ordinal::clmm(nAGQ = 12)", {
  tv <- read_xt_dta("tvsfpors")
  df <- data.frame(
    school = factor(as.numeric(tv$school)),
    thk_f = factor(as.numeric(tv$thk), ordered = TRUE),
    prethk = as.numeric(tv$prethk),
    cc = as.numeric(tv$cc),
    tv = as.numeric(tv$tv)
  )
  m_ol <- ordinal::clmm(thk_f ~ prethk + cc + tv + cc:tv + (1 | school), data = df, link = "logit", nAGQ = 12)
  m_op <- ordinal::clmm(thk_f ~ prethk + cc + tv + cc:tv + (1 | school), data = df, link = "probit", nAGQ = 12)
  ol_ct <- summary(m_ol)$coefficients
  op_ct <- summary(m_op)$coefficients
  ol_sd <- sqrt(as.numeric(ordinal::VarCorr(m_ol)$school))
  op_sd <- sqrt(as.numeric(ordinal::VarCorr(m_op)$school))

  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      "xtset school",
      "xtologit thk prethk cc##tv",
      'display "OL_LL=" %16.8f e(ll)',
      'display "OL_SD=" %16.10f e(sigma_u)',
      'display "OL_B_pre=" %16.10f _b[prethk]',
      'display "OL_B_cc=" %16.10f _b[1.cc]',
      'display "OL_B_tv=" %16.10f _b[1.tv]',
      'display "OL_B_cctv=" %16.10f _b[1.cc#1.tv]',
      'display "OL_B_c1=" %16.10f el(e(b),1,5)',
      'display "OL_B_c2=" %16.10f el(e(b),1,6)',
      'display "OL_B_c3=" %16.10f el(e(b),1,7)',
      'display "OL_SE_pre=" %16.10f _se[prethk]',
      'display "OL_SE_cc=" %16.10f _se[1.cc]',
      'display "OL_SE_tv=" %16.10f _se[1.tv]',
      'display "OL_SE_cctv=" %16.10f _se[1.cc#1.tv]',
      'display "OL_SE_c1=" %16.10f sqrt(el(e(V),5,5))',
      'display "OL_SE_c2=" %16.10f sqrt(el(e(V),6,6))',
      'display "OL_SE_c3=" %16.10f sqrt(el(e(V),7,7))',
      "xtoprobit thk prethk cc##tv",
      'display "OP_LL=" %16.8f e(ll)',
      'display "OP_SD=" %16.10f e(sigma_u)',
      'display "OP_B_pre=" %16.10f _b[prethk]',
      'display "OP_B_cc=" %16.10f _b[1.cc]',
      'display "OP_B_tv=" %16.10f _b[1.tv]',
      'display "OP_B_cctv=" %16.10f _b[1.cc#1.tv]',
      'display "OP_B_c1=" %16.10f el(e(b),1,5)',
      'display "OP_B_c2=" %16.10f el(e(b),1,6)',
      'display "OP_B_c3=" %16.10f el(e(b),1,7)',
      'display "OP_SE_pre=" %16.10f _se[prethk]',
      'display "OP_SE_cc=" %16.10f _se[1.cc]',
      'display "OP_SE_tv=" %16.10f _se[1.tv]',
      'display "OP_SE_cctv=" %16.10f _se[1.cc#1.tv]',
      'display "OP_SE_c1=" %16.10f sqrt(el(e(V),5,5))',
      'display "OP_SE_c2=" %16.10f sqrt(el(e(V),6,6))',
      'display "OP_SE_c3=" %16.10f sqrt(el(e(V),7,7))'
    ),
    data = "tvsfpors"
  )

  expect_identical(res$status, 0L, info = res$output)
  r_rows <- c("prethk", "cc", "tv", "cc:tv", "1|2", "2|3", "3|4")
  suf <- c("pre", "cc", "tv", "cctv", "c1", "c2", "c3")

  expect_dodo_vs_r(res, "OL_LL", as.numeric(stats::logLik(m_ol)), 5e-4)
  expect_dodo_vs_r(res, "OL_SD", ol_sd, 5e-4)
  expect_dodo_vs_r(res, "OP_LL", as.numeric(stats::logLik(m_op)), 5e-4)
  expect_dodo_vs_r(res, "OP_SD", op_sd, 5e-4)
  for (i in seq_along(r_rows)) {
    rn <- r_rows[[i]]
    sf <- suf[[i]]
    expect_dodo_vs_r(res, paste0("OL_B_", sf), ol_ct[rn, "Estimate"], 5e-4)
    expect_dodo_vs_r(res, paste0("OL_SE_", sf), ol_ct[rn, "Std. Error"], 5e-4)
    expect_dodo_vs_r(res, paste0("OP_B_", sf), op_ct[rn, "Estimate"], 5e-4)
    expect_dodo_vs_r(res, paste0("OP_SE_", sf), op_ct[rn, "Std. Error"], 5e-4)
  }
})

test_that("R oracle: xtpoisson re normal on ships matches lme4::glmer(poisson, nAGQ = 12)", {
  sh <- read_xt_dta("ships")
  sh2 <- sh[sh$service > 0 & !is.na(sh$accident), ]
  df <- data.frame(
    ship = factor(as.numeric(sh2$ship)),
    accident = as.numeric(sh2$accident),
    service = as.numeric(sh2$service),
    op_75_79 = as.numeric(sh2$op_75_79),
    co_65_69 = as.numeric(sh2$co_65_69),
    co_70_74 = as.numeric(sh2$co_70_74),
    co_75_79 = as.numeric(sh2$co_75_79)
  )
  m <- lme4::glmer(
    accident ~ op_75_79 + co_65_69 + co_70_74 + co_75_79 + offset(log(service)) + (1 | ship),
    data = df, family = stats::poisson(), nAGQ = 12
  )
  ct <- summary(m)$coefficients
  sd_r <- as.data.frame(lme4::VarCorr(m))$sdcor[[1]]
  order_idx <- c(2:5, 1L)

  res <- run_manual_example(
    c(
      'use "ships.dta", clear',
      "xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, exp(service) normal nolog",
      'display "LL=" %16.8f e(ll)',
      'display "SD=" %16.10f e(sigma_u)',
      'display "B_op=" %16.10f _b[op_75_79]',
      'display "B_c65=" %16.10f _b[co_65_69]',
      'display "B_c70=" %16.10f _b[co_70_74]',
      'display "B_c75=" %16.10f _b[co_75_79]',
      'display "B_cons=" %16.10f _b[_cons]',
      'display "SE_op=" %16.10f _se[op_75_79]',
      'display "SE_c65=" %16.10f _se[co_65_69]',
      'display "SE_c70=" %16.10f _se[co_70_74]',
      'display "SE_c75=" %16.10f _se[co_75_79]',
      'display "SE_cons=" %16.10f _se[_cons]'
    ),
    data = "ships"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_dodo_vs_r(res, "LL", as.numeric(stats::logLik(m)), 1e-3)
  expect_dodo_vs_r(res, "SD", sd_r, 1e-3)
  b_tags <- c("B_op", "B_c65", "B_c70", "B_c75", "B_cons")
  se_tags <- c("SE_op", "SE_c65", "SE_c70", "SE_c75", "SE_cons")
  for (i in seq_along(order_idx)) {
    row <- order_idx[[i]]
    expect_dodo_vs_r(res, b_tags[[i]], ct[row, "Estimate"], 1e-3)
    expect_dodo_vs_r(res, se_tags[[i]], ct[row, "Std. Error"], 1e-3)
  }
})

test_that("R oracle: xtprobit, xtlogit, xtcloglog re on quad1 match lme4::glmer(nAGQ = 12)", {
  q1 <- read_xt_dta("quad1")
  df <- data.frame(
    id = factor(as.numeric(q1$id)),
    z = as.numeric(q1$z),
    x1 = as.numeric(q1$x1),
    x2 = as.numeric(q1$x2),
    x3 = as.numeric(q1$x3),
    x4 = as.numeric(q1$x4),
    x5 = as.numeric(q1$x5),
    x6 = as.numeric(q1$x6)
  )
  m_pr <- lme4::glmer(z ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 | id), data = df, family = stats::binomial("probit"), nAGQ = 12)
  m_lo <- lme4::glmer(z ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 | id), data = df, family = stats::binomial("logit"), nAGQ = 12)
  m_cl <- lme4::glmer(z ~ x1 + x2 + x3 + x4 + x5 + x6 + (1 | id), data = df, family = stats::binomial("cloglog"), nAGQ = 12)

  res <- run_manual_example(
    c(
      'use "quad1.dta", clear',
      "xtset id",
      "xtprobit z x1-x6",
      'display "PR_LL=" %16.8f e(ll)',
      'display "PR_SD=" %16.10f e(sigma_u)',
      'display "PR_B_x1=" %16.10f _b[x1]',
      'display "PR_B_x2=" %16.10f _b[x2]',
      'display "PR_B_x3=" %16.10f _b[x3]',
      'display "PR_B_x4=" %16.10f _b[x4]',
      'display "PR_B_x5=" %16.10f _b[x5]',
      'display "PR_B_x6=" %16.10f _b[x6]',
      'display "PR_B_cons=" %16.10f _b[_cons]',
      'display "PR_SE_x1=" %16.10f _se[x1]',
      'display "PR_SE_x2=" %16.10f _se[x2]',
      'display "PR_SE_x3=" %16.10f _se[x3]',
      'display "PR_SE_x4=" %16.10f _se[x4]',
      'display "PR_SE_x5=" %16.10f _se[x5]',
      'display "PR_SE_x6=" %16.10f _se[x6]',
      'display "PR_SE_cons=" %16.10f _se[_cons]',
      "xtlogit z x1-x6, re nolog",
      'display "LO_LL=" %16.8f e(ll)',
      'display "LO_SD=" %16.10f e(sigma_u)',
      'display "LO_B_x1=" %16.10f _b[x1]',
      'display "LO_B_x2=" %16.10f _b[x2]',
      'display "LO_B_x3=" %16.10f _b[x3]',
      'display "LO_B_x4=" %16.10f _b[x4]',
      'display "LO_B_x5=" %16.10f _b[x5]',
      'display "LO_B_x6=" %16.10f _b[x6]',
      'display "LO_B_cons=" %16.10f _b[_cons]',
      'display "LO_SE_x1=" %16.10f _se[x1]',
      'display "LO_SE_x2=" %16.10f _se[x2]',
      'display "LO_SE_x3=" %16.10f _se[x3]',
      'display "LO_SE_x4=" %16.10f _se[x4]',
      'display "LO_SE_x5=" %16.10f _se[x5]',
      'display "LO_SE_x6=" %16.10f _se[x6]',
      'display "LO_SE_cons=" %16.10f _se[_cons]',
      "xtcloglog z x1-x6, re nolog",
      'display "CL_LL=" %16.8f e(ll)',
      'display "CL_SD=" %16.10f e(sigma_u)',
      'display "CL_B_x1=" %16.10f _b[x1]',
      'display "CL_B_x2=" %16.10f _b[x2]',
      'display "CL_B_x3=" %16.10f _b[x3]',
      'display "CL_B_x4=" %16.10f _b[x4]',
      'display "CL_B_x5=" %16.10f _b[x5]',
      'display "CL_B_x6=" %16.10f _b[x6]',
      'display "CL_B_cons=" %16.10f _b[_cons]',
      'display "CL_SE_x1=" %16.10f _se[x1]',
      'display "CL_SE_x2=" %16.10f _se[x2]',
      'display "CL_SE_x3=" %16.10f _se[x3]',
      'display "CL_SE_x4=" %16.10f _se[x4]',
      'display "CL_SE_x5=" %16.10f _se[x5]',
      'display "CL_SE_x6=" %16.10f _se[x6]',
      'display "CL_SE_cons=" %16.10f _se[_cons]'
    ),
    data = "quad1"
  )

  expect_identical(res$status, 0L, info = res$output)
  models <- list(PR = m_pr, LO = m_lo, CL = m_cl)
  order_idx <- c(2:7, 1L)
  suf <- c("x1", "x2", "x3", "x4", "x5", "x6", "cons")
  for (pfx in names(models)) {
    m <- models[[pfx]]
    ct <- summary(m)$coefficients
    sd_r <- as.data.frame(lme4::VarCorr(m))$sdcor[[1]]
    expect_dodo_vs_r(res, paste0(pfx, "_LL"), as.numeric(stats::logLik(m)), 2e-2)
    expect_dodo_vs_r(res, paste0(pfx, "_SD"), sd_r, 2e-3)
    for (i in seq_along(order_idx)) {
      row <- order_idx[[i]]
      expect_dodo_vs_r(res, paste0(pfx, "_B_", suf[[i]]), ct[row, "Estimate"], 2e-3)
      expect_dodo_vs_r(res, paste0(pfx, "_SE_", suf[[i]]), ct[row, "Std. Error"], 2e-3)
    }
  }
})

test_that("R oracle: xtgls panels(hetero) matches 1-step FGLS and nlme::gls ML", {
  inv <- read_xt_dta("invest2")
  df <- data.frame(
    company = factor(as.numeric(inv$company)),
    invest = as.numeric(inv$invest),
    market = as.numeric(inv$market),
    stock = as.numeric(inv$stock)
  )
  # 1-step FGLS with panel residual variances (1/T_i)
  m0 <- stats::lm(invest ~ market + stock, data = df)
  e0 <- stats::resid(m0)
  sig2_i <- tapply(e0^2, df$company, mean)
  w <- as.numeric(1 / sig2_i[as.character(df$company)])
  X <- stats::model.matrix(~ market + stock, data = df)
  y <- df$invest
  XtWX <- crossprod(X, X * w)
  b_fgls <- drop(solve(XtWX, crossprod(X, y * w)))
  se_fgls <- sqrt(diag(solve(XtWX)))

  # Iterated GLS (ML) matches nlme::gls with varIdent and method = "ML"
  m_ml <- nlme::gls(
    invest ~ market + stock,
    data = df,
    weights = nlme::varIdent(form = ~ 1 | company),
    method = "ML"
  )
  ct_ml <- summary(m_ml)$tTable

  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      "xtset company time",
      "xtgls invest market stock, panels(hetero)",
      'display "FG_B1=" %16.10f _b[market]',
      'display "FG_B2=" %16.10f _b[stock]',
      'display "FG_B0=" %16.10f _b[_cons]',
      'display "FG_SE1=" %16.10f _se[market]',
      'display "FG_SE2=" %16.10f _se[stock]',
      'display "FG_SE0=" %16.10f _se[_cons]',
      "xtgls invest market stock, panels(hetero) igls nmk",
      'display "ML_LL=" %16.8f e(ll)',
      'display "ML_B1=" %16.10f _b[market]',
      'display "ML_B2=" %16.10f _b[stock]',
      'display "ML_B0=" %16.10f _b[_cons]',
      'display "ML_SE1=" %16.10f _se[market]',
      'display "ML_SE2=" %16.10f _se[stock]',
      'display "ML_SE0=" %16.10f _se[_cons]'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_dodo_vs_r(res, "FG_B1", b_fgls[["market"]], 1e-5)
  expect_dodo_vs_r(res, "FG_B2", b_fgls[["stock"]], 1e-5)
  expect_dodo_vs_r(res, "FG_B0", b_fgls[["(Intercept)"]], 1e-5)
  expect_dodo_vs_r(res, "FG_SE1", se_fgls[["market"]], 1e-5)
  expect_dodo_vs_r(res, "FG_SE2", se_fgls[["stock"]], 1e-5)
  expect_dodo_vs_r(res, "FG_SE0", se_fgls[["(Intercept)"]], 1e-5)

  expect_dodo_vs_r(res, "ML_LL", as.numeric(stats::logLik(m_ml)), 1e-4)
  expect_dodo_vs_r(res, "ML_B1", ct_ml["market", "Value"], 1e-4)
  expect_dodo_vs_r(res, "ML_B2", ct_ml["stock", "Value"], 1e-4)
  expect_dodo_vs_r(res, "ML_B0", ct_ml["(Intercept)", "Value"], 1e-4)
  expect_dodo_vs_r(res, "ML_SE1", ct_ml["market", "Std.Error"], 1e-4)
  expect_dodo_vs_r(res, "ML_SE2", ct_ml["stock", "Std.Error"], 1e-4)
  expect_dodo_vs_r(res, "ML_SE0", ct_ml["(Intercept)", "Std.Error"], 1e-4)
})
