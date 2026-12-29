# Self-contained CI-safe R-as-oracle tests for Stata 19 Choice Models (`[CM]`).
# Only includes estimators empirically verified to agree identically between R and Stata 19:
#   - cmset / cmchoiceset / cmsummarize / cmtab vs base R & chisq.test(..., correct = FALSE)
#   - cmclogit vs mlogit::mlogit (exact on unbalanced choice sets, alt-specific + casevars, probs)
#   - cmrologit vs survival::coxph(..., strata(caseid)) (exact on untied, tied efron/breslow,
#     reverse, incomplete(0), and cluster SEs with Stata's sqrt(G/(G-1)) adjustment)
#   - nlogit (RUM) vs mlogit::mlogit(..., nests = ..., un.nest.el = FALSE)
# Excluded intentionally:
#   - cmrologit ties(exactm) on tied ranks (Stata exact marginal != R discrete conditional exact)
#   - cmmixlogit / cmmprobit (different QMC sequences / error-variance normalization)

test_that("cmset, cmchoiceset, cmsummarize, cmtab agree with base R", {
  set.seed(2026)
  rows <- list()
  for (i in 1:60) {
    alts <- if (i %% 3 == 0) 1:3 else 1:4
    inc <- round(rnorm(1, mean = 50, sd = 12), 2)
    grp <- as.integer(i %% 2 == 0)
    price <- round(runif(length(alts), 10, 40), 2)
    u <- -0.05 * price + 0.02 * grp * (alts - 1)
    pr <- exp(u - max(u)) / sum(exp(u - max(u)))
    chosen <- as.integer(seq_along(alts) == sample.int(length(alts), 1, prob = pr))
    rows[[i]] <- data.frame(id = i, alt = alts, choice = chosen, price = price, inc = inc, grp = grp)
  }
  df <- do.call(rbind, rows)
  workdir <- tempfile("cm_oracle_desc_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "desc.dta")
  haven::write_dta(df, dta_path)

  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "cmset id alt",
    'display "CS_N=" r(n_cases)',
    "cmchoiceset",
    'display "CSS_N=" r(N)',
    "cmsummarize price, choice(choice)",
    "cmtab grp, choice(choice) chi2",
    'display "TAB_CHI2=" %16.10f r(chi2)',
    'display "TAB_P=" %16.10f r(p)'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  ch <- df[df$choice == 1, ]
  ct <- suppressWarnings(chisq.test(table(ch$alt, ch$grp), correct = FALSE))
  expect_equal(grab("CS_N"), 60)
  expect_equal(grab("CSS_N"), 60)
  expect_equal(grab("TAB_CHI2"), unname(ct$statistic), tolerance = 1e-6)
  expect_equal(grab("TAB_P"), unname(ct$p.value), tolerance = 1e-6)
  expect_match(out, "1 2 3\\s*\\|\\s*20\\s+33\\.33")
  expect_match(out, "1 2 3 4\\s*\\|\\s*40\\s+66\\.67")
})

test_that("cmclogit matches mlogit::mlogit identically on unbalanced choice sets", {
  skip_if_not_installed("mlogit")
  set.seed(101)
  n_cases <- 240
  beta_x <- -0.45
  b_alt <- c(0, 0.35, -0.40, 0.15)
  g_alt <- c(0, 0.20, -0.15, 0.30)
  rows <- list()
  for (i in seq_len(n_cases)) {
    alts <- if (i %% 4 == 0) 1:3 else 1:4
    z <- rnorm(1)
    x <- rnorm(length(alts), sd = 1.2)
    eta <- beta_x * x + b_alt[alts] + g_alt[alts] * z
    pr <- exp(eta - max(eta)) / sum(exp(eta - max(eta)))
    chosen <- as.integer(seq_along(alts) == sample.int(length(alts), 1, prob = pr))
    rows[[i]] <- data.frame(id = i, alt = alts, choice = chosen, x = x, z = z)
  }
  df <- do.call(rbind, rows)
  df_ml <- df
  df_ml$alt_f <- factor(df_ml$alt, levels = 1:4, labels = c("A1", "A2", "A3", "A4"))
  df_ml$ch_l <- as.logical(df_ml$choice == 1)
  m_data <- mlogit::dfidx(df_ml, choice = "ch_l", idx = list("id", "alt_f"), drop.index = FALSE)
  fit_r <- mlogit::mlogit(ch_l ~ x | z, data = m_data, reflevel = "A1")
  ct_r <- summary(fit_r)$CoefTable
  pr_r <- predict(fit_r, newdata = m_data)

  workdir <- tempfile("cm_oracle_clogit_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "cl.dta")
  haven::write_dta(df, dta_path)

  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "cmset id alt",
    "cmclogit choice x, casevars(z) basealternative(1)",
    'display "LL=" %18.10f e(ll)',
    'display "B_X=" %16.10f _b[alt:x]',
    'display "SE_X=" %16.10f _se[alt:x]',
    'display "B_A2Z=" %16.10f _b[2:z]',
    'display "SE_A2Z=" %16.10f _se[2:z]',
    'display "B_A2C=" %16.10f _b[2:_cons]',
    'display "B_A4Z=" %16.10f _b[4:z]',
    "predict p",
    'display "P1=" %16.10f p[1]',
    'display "P2=" %16.10f p[2]',
    'display "P3=" %16.10f p[3]',
    'display "P4=" %16.10f p[4]'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  expect_equal(grab("LL"), as.numeric(logLik(fit_r)), tolerance = 1e-6)
  expect_equal(grab("B_X"), unname(ct_r["x", "Estimate"]), tolerance = 1e-5)
  expect_equal(grab("SE_X"), unname(ct_r["x", "Std. Error"]), tolerance = 1e-5)
  expect_equal(grab("B_A2Z"), unname(ct_r["z:A2", "Estimate"]), tolerance = 1e-5)
  expect_equal(grab("SE_A2Z"), unname(ct_r["z:A2", "Std. Error"]), tolerance = 1e-5)
  expect_equal(grab("B_A2C"), unname(ct_r["(Intercept):A2", "Estimate"]), tolerance = 1e-5)
  expect_equal(grab("B_A4Z"), unname(ct_r["z:A4", "Estimate"]), tolerance = 1e-5)
  expect_equal(grab("P1"), unname(pr_r[1, "A1"]), tolerance = 1e-5)
  expect_equal(grab("P2"), unname(pr_r[1, "A2"]), tolerance = 1e-5)
  expect_equal(grab("P3"), unname(pr_r[1, "A3"]), tolerance = 1e-5)
  expect_equal(grab("P4"), unname(pr_r[1, "A4"]), tolerance = 1e-5)
})

test_that("cmrologit matches survival::coxph identically (untied, efron, breslow, reverse, incomplete, cluster)", {
  set.seed(202)
  n_cases <- 60
  n_alts <- 5
  b_true <- c(0.8, -0.6)
  rows <- list()
  for (i in seq_len(n_cases)) {
    x1 <- rnorm(n_alts)
    x2 <- rnorm(n_alts)
    u <- x1 * b_true[1] + x2 * b_true[2] - log(-log(runif(n_alts)))
    rk <- rank(-u) # 1 = best (for reverse)
    if (i %% 3 == 0) rk[rk == 2] <- 1 # ties
    if (i %% 5 == 0) rk[rk == max(rk)] <- 0 # incomplete
    rows[[i]] <- data.frame(caseid = i, grp = ((i - 1) %% 15) + 1, alt = seq_len(n_alts),
                            rk = rk, x1 = x1, x2 = x2)
  }
  df <- do.call(rbind, rows)
  df_untied <- df[!(df$caseid %% 3 == 0 | df$caseid %% 5 == 0), ]

  f_un <- survival::coxph(survival::Surv(rk, rep(1, nrow(df_untied))) ~ x1 + x2 + strata(caseid),
                          data = df_untied, ties = "exact")
  # Reverse: rk=1 is best, rk=0 is incomplete (censored)
  ev_t <- ifelse(df$rk == 0, max(df$rk) + 1, df$rk)
  ev_s <- as.integer(df$rk != 0)
  f_ef <- survival::coxph(survival::Surv(ev_t, ev_s) ~ x1 + x2 + strata(caseid), data = df, ties = "efron")
  f_br <- survival::coxph(survival::Surv(ev_t, ev_s) ~ x1 + x2 + strata(caseid), data = df, ties = "breslow")
  f_cl <- survival::coxph(survival::Surv(ev_t, ev_s) ~ x1 + x2 + strata(caseid), data = df, ties = "efron", cluster = grp)
  g_cnt <- length(unique(df$grp))
  cl_adj <- sqrt(g_cnt / (g_cnt - 1))

  workdir <- tempfile("cm_oracle_rologit_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_u <- file.path(workdir, "rou.dta")
  dta_t <- file.path(workdir, "rot.dta")
  haven::write_dta(df_untied, dta_u)
  haven::write_dta(df, dta_t)

  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_u),
    "cmset caseid alt",
    "cmrologit rk x1 x2, reverse ties(exactm)",
    'display "UN_LL=" %18.10f e(ll)',
    'display "UN_B1=" %16.10f _b[x1]',
    'display "UN_B2=" %16.10f _b[x2]',
    sprintf('use "%s", clear', dta_t),
    "cmset caseid alt",
    "cmrologit rk x1 x2, reverse incomplete(0) ties(efron)",
    'display "EF_LL=" %18.10f e(ll)',
    'display "EF_B1=" %16.10f _b[x1]',
    'display "EF_SE1=" %16.10f _se[x1]',
    "cmrologit rk x1 x2, reverse incomplete(0) ties(breslow)",
    'display "BR_LL=" %18.10f e(ll)',
    'display "BR_B1=" %16.10f _b[x1]',
    "cmrologit rk x1 x2, reverse incomplete(0) ties(efron) vce(cluster grp)",
    'display "CL_SE1=" %16.10f _se[x1]',
    'display "CL_SE2=" %16.10f _se[x2]'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  expect_equal(grab("UN_LL"), f_un$loglik[2], tolerance = 1e-6)
  expect_equal(grab("UN_B1"), unname(coef(f_un)["x1"]), tolerance = 1e-5)
  expect_equal(grab("UN_B2"), unname(coef(f_un)["x2"]), tolerance = 1e-5)
  expect_equal(grab("EF_LL"), f_ef$loglik[2], tolerance = 1e-6)
  expect_equal(grab("EF_B1"), unname(coef(f_ef)["x1"]), tolerance = 1e-5)
  expect_equal(grab("EF_SE1"), unname(sqrt(vcov(f_ef)["x1", "x1"])), tolerance = 1e-5)
  expect_equal(grab("BR_LL"), f_br$loglik[2], tolerance = 1e-6)
  expect_equal(grab("BR_B1"), unname(coef(f_br)["x1"]), tolerance = 1e-5)
  expect_equal(grab("CL_SE1"), unname(sqrt(vcov(f_cl)["x1", "x1"])) * cl_adj, tolerance = 1e-5)
  expect_equal(grab("CL_SE2"), unname(sqrt(vcov(f_cl)["x2", "x2"])) * cl_adj, tolerance = 1e-5)
})

test_that("nlogit RUM matches mlogit::mlogit(..., nests=..., un.nest.el=FALSE)", {
  skip_if_not_installed("mlogit")
  set.seed(303)
  # Generate synthetic 2-level nested logit data (2 nests: N1 = {A1, A2}, N2 = {B1, B2})
  n_cases <- 300
  tau1 <- 0.7
  tau2 <- 0.85
  b_x1 <- -0.8
  b_x2 <- 0.5
  b_z1 <- 0.4
  rows <- list()
  for (i in seq_len(n_cases)) {
    z <- rnorm(1)
    x1 <- rnorm(4)
    x2 <- rnorm(4)
    xb2 <- b_x1 * x1 + b_x2 * x2
    iv1 <- log(sum(exp(xb2[1:2] / tau1)))
    iv2 <- log(sum(exp(xb2[3:4] / tau2)))
    u_top <- c(b_z1 * z + tau1 * iv1, tau2 * iv2)
    p_top <- exp(u_top - max(u_top)) / sum(exp(u_top - max(u_top)))
    p_all <- c(
      p_top[1] * exp(xb2[1:2] / tau1 - iv1),
      p_top[2] * exp(xb2[3:4] / tau2 - iv2)
    )
    chosen <- as.integer(1:4 == sample.int(4, 1, prob = p_all))
    rows[[i]] <- data.frame(
      id = i, alt = 1:4, nest = c(1L, 1L, 2L, 2L),
      choice = chosen, x1 = x1, x2 = x2, z = z
    )
  }
  df <- do.call(rbind, rows)
  df_ml <- df
  df_ml$alt_f <- factor(df_ml$alt, levels = 1:4, labels = c("A1", "A2", "B1", "B2"))
  df_ml$ch_l <- as.logical(df_ml$choice == 1)
  df_ml$n1_z <- as.integer(df_ml$nest == 1) * df_ml$z
  m_data <- mlogit::dfidx(df_ml, choice = "ch_l", idx = list("id", "alt_f"), drop.index = FALSE)
  fit_r <- mlogit::mlogit(
    ch_l ~ x1 + x2 + n1_z | 0, data = m_data,
    nests = list(N1 = c("A1", "A2"), N2 = c("B1", "B2")),
    un.nest.el = FALSE
  )
  co_r <- coef(fit_r)

  workdir <- tempfile("cm_oracle_nlogit_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "nl.dta")
  haven::write_dta(df, dta_path)

  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "nlogit choice x1 x2 || nest: z, base(2) || alt:, noconst case(id)",
    'display "LL=" %18.10f e(ll)',
    'display "B_X1=" %16.10f _b[alt:x1]',
    'display "B_X2=" %16.10f _b[alt:x2]',
    'display "TAU1=" %16.10f _b[/1_tau]',
    'display "TAU2=" %16.10f _b[/2_tau]'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  expect_equal(grab("LL"), as.numeric(logLik(fit_r)), tolerance = 1e-4)
  expect_equal(grab("B_X1"), unname(co_r["x1"]), tolerance = 1e-3)
  expect_equal(grab("B_X2"), unname(co_r["x2"]), tolerance = 1e-3)
  expect_equal(grab("TAU1"), unname(co_r["iv:N1"]), tolerance = 5e-3)
  expect_equal(grab("TAU2"), unname(co_r["iv:N2"]), tolerance = 5e-3)
})

test_that("cmclogit fweight matches replicated mlogit and pweight enforces robust", {
  skip_if_not_installed("mlogit")
  set.seed(404)
  rows <- list()
  rep_rows <- list()
  rep_id <- 1L
  for (i in 1:60) {
    w <- sample(1:4, 1)
    x <- rnorm(3)
    z <- rnorm(1)
    u <- -0.6 * x + c(0, 0.3, -0.2) + c(0, 0.25, -0.15) * z
    pr <- exp(u - max(u)) / sum(exp(u - max(u)))
    ch <- as.integer(1:3 == sample.int(3, 1, prob = pr))
    rows[[i]] <- data.frame(id = i, alt = 1:3, choice = ch, x = x, z = z, w = w)
    for (k in seq_len(w)) {
      rep_rows[[rep_id]] <- data.frame(id = rep_id, alt = 1:3, choice = ch, x = x, z = z)
      rep_id <- rep_id + 1L
    }
  }
  df <- do.call(rbind, rows)
  df_rep <- do.call(rbind, rep_rows)
  df_rep$alt_f <- factor(df_rep$alt, levels = 1:3, labels = c("A1", "A2", "A3"))
  df_rep$ch_l <- as.logical(df_rep$choice == 1)
  m_data <- mlogit::dfidx(df_rep, choice = "ch_l", idx = list("id", "alt_f"), drop.index = FALSE)
  fit_r <- mlogit::mlogit(ch_l ~ x | z, data = m_data, reflevel = "A1")
  ct_r <- summary(fit_r)$CoefTable

  workdir <- tempfile("cm_oracle_wt_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "wt.dta")
  haven::write_dta(df, dta_path)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "cmset id alt",
    "cmclogit choice x [fw=w], casevars(z) basealternative(1)",
    'display "LL=" %18.10f e(ll)',
    'display "N=" %12.0f e(N)',
    'display "NC=" %12.0f e(N_case)',
    'display "B_X=" %16.10f _b[alt:x]',
    'display "SE_X=" %16.10f _se[alt:x]',
    "cmclogit choice x [fw=w], casevars(z) basealternative(1) vce(robust)",
    'display "R_SE_X=" %16.10f _se[alt:x]',
    "cmclogit choice x [pw=w], casevars(z) basealternative(1)",
    'display "PW_VCE=" e(vce)',
    "capture cmclogit choice x [pw=w], casevars(z) basealternative(1) vce(oim)",
    'display "PW_OIM_RC=" _rc'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))
  expect_equal(grab("LL"), as.numeric(logLik(fit_r)), tolerance = 1e-6)
  expect_equal(grab("N"), nrow(df_rep))
  expect_equal(grab("NC"), rep_id - 1L)
  expect_equal(grab("B_X"), unname(ct_r["x", "Estimate"]), tolerance = 1e-5)
  expect_equal(grab("SE_X"), unname(ct_r["x", "Std. Error"]), tolerance = 1e-5)
  expect_true(is.finite(grab("R_SE_X")) && grab("R_SE_X") > 0)
  expect_match(out, "PW_VCE=robust")
  expect_equal(grab("PW_OIM_RC"), 198)
})

test_that("cmrologit supports fweight and offset matching survival::coxph", {
  set.seed(505)
  rows <- list()
  for (i in 1:40) {
    w <- sample(1:3, 1)
    x1 <- rnorm(4)
    x2 <- rnorm(4)
    off <- rnorm(4, sd = 0.4)
    u <- 0.7 * x1 - 0.5 * x2 + off - log(-log(runif(4)))
    rk <- rank(-u)
    rows[[i]] <- data.frame(caseid = i, alt = 1:4, rk = rk, x1 = x1, x2 = x2, off = off, w = w)
  }
  df <- do.call(rbind, rows)
  rep_rows <- list()
  rid <- 1L
  for (i in 1:40) {
    wi <- rows[[i]]$w[1]
    for (k in seq_len(wi)) {
      r <- rows[[i]]
      r$caseid <- rid
      rep_rows[[rid]] <- r
      rid <- rid + 1L
    }
  }
  df_rep <- do.call(rbind, rep_rows)
  fit_r <- survival::coxph(
    survival::Surv(rk, rep(1, nrow(df_rep))) ~ x1 + x2 + offset(off) + strata(caseid),
    data = df_rep, ties = "exact"
  )

  workdir <- tempfile("cm_oracle_rowt_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "rowt.dta")
  haven::write_dta(df, dta_path)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "cmset caseid alt",
    "cmrologit rk x1 x2 [fw=w], reverse offset(off) noheader",
    'display "LL=" %18.10f e(ll)',
    'display "B1=" %16.10f _b[x1]',
    'display "SE1=" %16.10f _se[x1]',
    'display "B2=" %16.10f _b[x2]',
    "predict xb, xb",
    'display "XB1=" %16.10f xb[1]'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))
  expect_equal(grab("LL"), f_ll <- fit_r$loglik[2], tolerance = 1e-6)
  expect_equal(grab("B1"), unname(coef(fit_r)["x1"]), tolerance = 1e-5)
  expect_equal(grab("SE1"), unname(sqrt(vcov(fit_r)["x1", "x1"])), tolerance = 1e-5)
  expect_equal(grab("B2"), unname(coef(fit_r)["x2"]), tolerance = 1e-5)
  xb1_exp <- df$off[1] + df$x1[1] * coef(fit_r)["x1"] + df$x2[1] * coef(fit_r)["x2"]
  expect_equal(grab("XB1"), unname(xb1_exp), tolerance = 1e-5)
})

test_that("CM margins dydx handles casevars, factor vars, multi-var dydx, and _b[1._outcome#2._at]", {
  set.seed(606)
  n_cases <- 150
  rows <- list()
  for (i in seq_len(n_cases)) {
    x <- rnorm(3)
    z <- rnorm(1)
    grp <- as.integer(i %% 2 == 0)
    u <- -0.5 * x + c(0, 0.3, -0.2) + c(0, 0.4, -0.3) * z + c(0, 0.5, -0.4) * grp
    pr <- exp(u - max(u)) / sum(exp(u - max(u)))
    ch <- as.integer(1:3 == sample.int(3, 1, prob = pr))
    rows[[i]] <- data.frame(id = i, alt = 1:3, choice = ch, x = x, z = z, grp = grp)
  }
  df <- do.call(rbind, rows)

  workdir <- tempfile("cm_oracle_mfx_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "mfx.dta")
  haven::write_dta(df, dta_path)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "cmset id alt",
    "cmclogit choice x, casevars(z i.grp) basealternative(1)",
    'display "BX=" %16.10f _b[alt:x]',
    'display "GZ2=" %16.10f _b[2:z]',
    'display "GZ3=" %16.10f _b[3:z]',
    'display "GG2=" %16.10f _b[2:1.grp]',
    'display "GG3=" %16.10f _b[3:1.grp]',
    'display "C2=" %16.10f _b[2:_cons]',
    'display "C3=" %16.10f _b[3:_cons]',
    "margins, dydx(z) outcome(2)",
    'display "AME_Z2=" %16.10f el(r(b),1,1)',
    "margins, dydx(grp) outcome(2)",
    'display "AME_G2=" %16.10f el(r(b),1,1)',
    "margins, dydx(z grp) outcome(2)",
    'display "M_Z2=" %16.10f el(r(b),1,1)',
    'display "M_G2=" %16.10f el(r(b),1,2)',
    "margins, at(z=(-1 1)) outcome(1) post",
    'display "B_AT2=" %16.10f _b[2._at]',
    "nlcom _b[2._at] - _b[1._at]",
    'display "NL_D=" %16.10f el(r(b),1,1)',
    "cmclogit choice x, casevars(z i.grp) basealternative(1)",
    "margins, at(z=(-1 1)) outcome(1 2) post",
    'display "B_O1A2=" %16.10f _b[1._outcome#2._at]'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  bx <- grab("BX"); gz <- c(0, grab("GZ2"), grab("GZ3")); gg <- c(0, grab("GG2"), grab("GG3")); cc <- c(0, grab("C2"), grab("C3"))
  p_fn <- function(z_vec, g_vec) {
    mat <- matrix(0, nrow = n_cases, ncol = 3)
    for (i in seq_len(n_cases)) {
      idx <- ((i - 1) * 3 + 1):(i * 3)
      u <- bx * df$x[idx] + cc + gz * z_vec[i] + gg * g_vec[i]
      mat[i, ] <- exp(u - max(u)) / sum(exp(u - max(u)))
    }
    mat
  }
  z0 <- df$z[seq(1, nrow(df), by = 3)]
  g0 <- df$grp[seq(1, nrow(df), by = 3)]
  pm <- p_fn(z0, g0)
  gbar <- pm %*% gz
  ame_z2 <- mean(pm[, 2] * (gz[2] - gbar))
  ame_g2 <- mean(p_fn(z0, rep(1, n_cases))[, 2] - p_fn(z0, rep(0, n_cases))[, 2])
  p_m1 <- mean(p_fn(rep(-1, n_cases), g0)[, 1])
  p_p1 <- mean(p_fn(rep(1, n_cases), g0)[, 1])

  expect_equal(grab("AME_Z2"), ame_z2, tolerance = 1e-5)
  expect_equal(grab("AME_G2"), ame_g2, tolerance = 1e-5)
  expect_equal(grab("M_Z2"), ame_z2, tolerance = 1e-5)
  expect_equal(grab("M_G2"), ame_g2, tolerance = 1e-5)
  expect_equal(grab("B_AT2"), p_p1, tolerance = 1e-5)
  expect_equal(grab("NL_D"), p_p1 - p_m1, tolerance = 1e-5)
  expect_equal(grab("B_O1A2"), p_p1, tolerance = 1e-5)
})

test_that("cmroprobit top-1 incomplete matches cmmprobit, and misc parity checks hold", {
  set.seed(707)
  rows <- list()
  for (i in 1:80) {
    x <- rnorm(3)
    u <- 0.8 * x + rnorm(3, sd = 0.8)
    ch <- as.integer(seq_len(3) == which.max(u))
    rows[[i]] <- data.frame(id = i, alt = 1:3, choice = ch, x = x, nest = c(1L, 1L, 2L), z = rnorm(1))
  }
  df <- do.call(rbind, rows)
  df$x2 <- rnorm(nrow(df))
  df_miss <- df
  df_miss$x[1] <- NA_real_

  workdir <- tempfile("cm_oracle_misc_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_p <- file.path(workdir, "p.dta")
  dta_m <- file.path(workdir, "m.dta")
  haven::write_dta(df, dta_p)
  haven::write_dta(df_miss, dta_m)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_p),
    "capture cmset id",
    'display "CS1_RC=" _rc',
    "capture cmset id nest alt, noalternatives",
    'display "CS3_RC=" _rc',
    "cmset id alt",
    "cmmprobit choice x, intpoints(120) nolog",
    'display "MP_LL=" %16.8f e(ll)',
    'display "MP_B=" %16.8f _b[alt:x]',
    "cmroprobit choice x, incomplete(0) intpoints(120) nolog",
    'display "RP_LL=" %16.8f e(ll)',
    'display "RP_B=" %16.8f _b[alt:x]',
    "constraint 1 [alt]x = 1",
    "cmclogit choice x, constraints(1) nolog",
    'display "CL_RANK=" e(rank)',
    "capture margins",
    sprintf('use "%s", clear', dta_p),
    "cmset id alt",
    "cmrologit choice x, nolog",
    "capture margins",
    'display "RO_MAR_RC=" _rc',
    sprintf('use "%s", clear', dta_m),
    "nlogit choice x || nest: z, base(2) || alt:, case(id) nolog",
    'display "NL_N=" e(N)',
    "nlogit",
    "capture margins",
    'display "NL_MAR_RC=" _rc',
    "estat summarize",
    sprintf('use "%s", clear', dta_p),
    "cmset id alt",
    "constraint 2 [/Normal]corr(x,x2) = 0",
    "cmmixlogit choice, random(x x2, correlated) constraints(2) intpoints(40) nolog",
    'display "MX_RANK=" e(rank)',
    'display "MX_CORR=" %12.6f _b[/Normal:corr(x,x2)]',
    "predict sc*, scores",
    "estat summarize",
    "cmmixlogit choice, random(x x2, correlated) corrmetric(covariance) intpoints(40) nolog",
    'display "MX_COV_K=" e(k)'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))
  expect_equal(grab("CS1_RC"), 198)
  expect_equal(grab("CS3_RC"), 198)
  expect_equal(grab("RP_LL"), grab("MP_LL"), tolerance = 1e-4)
  expect_equal(grab("RP_B"), grab("MP_B"), tolerance = 1e-3)
  expect_equal(grab("CL_RANK"), 2)
  expect_equal(grab("RO_MAR_RC"), 321)
  expect_equal(grab("NL_MAR_RC"), 321)
  expect_equal(grab("NL_N"), (80 - 1) * 3)
  expect_match(out, "alt equations")
  expect_match(out, "\\bz\\b")
  expect_equal(grab("MX_RANK"), 6)
  expect_equal(grab("MX_CORR"), 0, tolerance = 1e-10)
  expect_match(out, "\\bx2\\b")
  expect_equal(grab("MX_COV_K"), 7)
})

test_that("CM margins dydx on alt-specific vars defaults to all alternatives and isolates multi-var contrast", {
  set.seed(808)
  n_cases <- 120
  rows <- list()
  for (i in seq_len(n_cases)) {
    x <- rnorm(3)
    z <- rnorm(1)
    grp <- as.integer(i %% 2 == 0)
    u <- -0.7 * x + c(0, 0.25, -0.3) + c(0, 0.45, -0.35) * z + c(0, 0.5, -0.4) * grp
    pr <- exp(u - max(u)) / sum(exp(u - max(u)))
    ch <- as.integer(1:3 == sample.int(3, 1, prob = pr))
    rows[[i]] <- data.frame(id = i, alt = 1:3, choice = ch, x = x, z = z, grp = grp)
  }
  df <- do.call(rbind, rows)

  workdir <- tempfile("cm_oracle_dydx_alt_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_path <- file.path(workdir, "da.dta")
  haven::write_dta(df, dta_path)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    "cmset id alt",
    "cmclogit choice x, casevars(z i.grp) basealternative(1) nolog",
    'display "BX=" %16.10f _b[alt:x]',
    'display "GZ2=" %16.10f _b[2:z]',
    'display "GZ3=" %16.10f _b[3:z]',
    'display "GG2=" %16.10f _b[2:1.grp]',
    'display "GG3=" %16.10f _b[3:1.grp]',
    'display "C2=" %16.10f _b[2:_cons]',
    'display "C3=" %16.10f _b[3:_cons]',
    "margins, dydx(x)",
    "matrix b9 = r(b)",
    "matrix v9 = r(V)",
    'display "NC9=" colsof(b9)',
    paste(sprintf('display "B9_%d=" %%16.10f el(b9,1,%d)', 1:9, 1:9)),
    paste(sprintf('display "V9_%d=" %%16.10f el(v9,%d,%d)', 1:9, 1:9, 1:9)),
    "margins, dydx(x) outcome(1) alternative(2 3)",
    "matrix b2 = r(b)",
    'display "NC2=" colsof(b2)',
    'display "B2_1=" %16.10f el(b2,1,1)',
    'display "B2_2=" %16.10f el(b2,1,2)',
    "margins, dydx(x) alternative(simultaneous)",
    "matrix bs = r(b)",
    'display "NCS=" colsof(bs)',
    'display "BS_1=" %16.10f el(bs,1,1)',
    'display "BS_2=" %16.10f el(bs,1,2)',
    'display "BS_3=" %16.10f el(bs,1,3)',
    "margins, dydx(x z) outcome(1)",
    "matrix bxz = r(b)",
    'display "NCXZ=" colsof(bxz)',
    "margins, dydx(z grp) at(z=(-1 1)) outcome(2) contrast(atcontrast(r) nowald)",
    "matrix bc = r(b)",
    'display "NCC=" colsof(bc)',
    'display "BC_1=" %16.10f el(bc,1,1)',
    'display "BC_2=" %16.10f el(bc,1,2)',
    "margins, dydx(x) outcome(1) post",
    'display "P11=" %16.10f _b[1._outcome#1.alt]',
    'display "P12=" %16.10f _b[1._outcome#2.alt]'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  bx <- grab("BX"); gz <- c(0, grab("GZ2"), grab("GZ3")); gg <- c(0, grab("GG2"), grab("GG3")); cc <- c(0, grab("C2"), grab("C3"))
  p_fn <- function(z_vec, g_vec) {
    mat <- matrix(0, nrow = n_cases, ncol = 3)
    for (i in seq_len(n_cases)) {
      idx <- ((i - 1) * 3 + 1):(i * 3)
      u <- bx * df$x[idx] + cc + gz * z_vec[i] + gg * g_vec[i]
      mat[i, ] <- exp(u - max(u)) / sum(exp(u - max(u)))
    }
    mat
  }
  z0 <- df$z[seq(1, nrow(df), by = 3)]
  g0 <- df$grp[seq(1, nrow(df), by = 3)]
  pm <- p_fn(z0, g0)

  expect_equal(grab("NC9"), 9)
  k <- 1L
  for (o in 1:3) {
    for (a in 1:3) {
      exp_oa <- mean(bx * pm[, o] * ((o == a) - pm[, a]))
      expect_equal(grab(paste0("B9_", k)), exp_oa, tolerance = 1e-5)
      expect_true(is.finite(grab(paste0("V9_", k))) && grab(paste0("V9_", k)) > 0)
      k <- k + 1L
    }
  }
  exp_11 <- mean(bx * pm[, 1] * (1 - pm[, 1]))
  exp_12 <- mean(bx * pm[, 1] * (-pm[, 2]))
  exp_13 <- mean(bx * pm[, 1] * (-pm[, 3]))
  expect_equal(grab("NC2"), 2)
  expect_equal(grab("B2_1"), exp_12, tolerance = 1e-5)
  expect_equal(grab("B2_2"), exp_13, tolerance = 1e-5)
  expect_equal(grab("NCS"), 3)
  expect_equal(grab("BS_1"), 0, tolerance = 1e-10)
  expect_equal(grab("BS_2"), 0, tolerance = 1e-10)
  expect_equal(grab("BS_3"), 0, tolerance = 1e-10)
  expect_equal(grab("NCXZ"), 4)
  expect_equal(grab("P11"), exp_11, tolerance = 1e-5)
  expect_equal(grab("P12"), exp_12, tolerance = 1e-5)

  pm_m1 <- p_fn(rep(-1, n_cases), g0)
  pm_p1 <- p_fn(rep(1, n_cases), g0)
  dz_m1 <- mean(pm_m1[, 2] * (gz[2] - pm_m1 %*% gz))
  dz_p1 <- mean(pm_p1[, 2] * (gz[2] - pm_p1 %*% gz))
  dg_m1 <- mean(p_fn(rep(-1, n_cases), rep(1, n_cases))[, 2] - p_fn(rep(-1, n_cases), rep(0, n_cases))[, 2])
  dg_p1 <- mean(p_fn(rep(1, n_cases), rep(1, n_cases))[, 2] - p_fn(rep(1, n_cases), rep(0, n_cases))[, 2])
  expect_equal(grab("NCC"), 2)
  expect_equal(grab("BC_1"), dz_p1 - dz_m1, tolerance = 1e-5)
  expect_equal(grab("BC_2"), dg_p1 - dg_m1, tolerance = 1e-5)
  expect_true(abs((dz_p1 - dz_m1) - (dg_p1 - dg_m1)) > 1e-4)
})

test_that("CM weighted margins, fweight default basealternative/intpoints, and iweight VCE rejection", {
  set.seed(909)
  rows <- list()
  rep_rows <- list()
  rid <- 1L
  for (i in 1:30) {
    x <- rnorm(3)
    if (i <= 16) {
      ch_alt <- 1L
      w <- 1L
    } else if (i <= 26) {
      ch_alt <- 2L
      w <- 3L
    } else {
      ch_alt <- 3L
      w <- 1L
    }
    z <- if (ch_alt == 2L) 1.2 + rnorm(1, sd = 0.8) else -0.4 + rnorm(1, sd = 0.8)
    ch <- as.integer(1:3 == ch_alt)
    df_i <- data.frame(id = i, alt = 1:3, choice = ch, x = x, z = z, w = w)
    rows[[i]] <- df_i
    for (k in seq_len(w)) {
      r <- df_i
      r$id <- rid
      rep_rows[[rid]] <- r
      rid <- rid + 1L
    }
  }
  df <- do.call(rbind, rows)
  df_rep <- do.call(rbind, rep_rows)

  workdir <- tempfile("cm_oracle_wmar_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_w <- file.path(workdir, "w.dta")
  dta_r <- file.path(workdir, "r.dta")
  haven::write_dta(df, dta_w)
  haven::write_dta(df_rep, dta_r)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_w),
    "cmset id alt",
    "cmclogit choice x [fw=w], casevars(z) nolog",
    'display "BASE_W=" e(base)',
    "margins",
    "matrix mw = r(b)",
    'display "MW_1=" %16.10f el(mw,1,1)',
    'display "MW_2=" %16.10f el(mw,1,2)',
    'display "MW_3=" %16.10f el(mw,1,3)',
    "margins, noweights",
    "matrix mu = r(b)",
    'display "MU_1=" %16.10f el(mu,1,1)',
    'display "MU_2=" %16.10f el(mu,1,2)',
    'display "MU_3=" %16.10f el(mu,1,3)',
    "capture cmclogit choice x [iw=w], vce(robust)",
    'display "IW_ROB_RC=" _rc',
    "capture cmclogit choice x [iw=w], vce(cluster id)",
    'display "IW_CL_RC=" _rc',
    "cmmixlogit choice [fw=w], random(x) nolog",
    'display "IP_W=" e(intpoints)',
    sprintf('use "%s", clear', dta_r),
    "cmset id alt",
    "cmclogit choice x, casevars(z) nolog",
    'display "BASE_R=" e(base)',
    "margins",
    "matrix mr = r(b)",
    'display "MR_1=" %16.10f el(mr,1,1)',
    'display "MR_2=" %16.10f el(mr,1,2)',
    'display "MR_3=" %16.10f el(mr,1,3)',
    "cmmixlogit choice, random(x) nolog",
    'display "IP_R=" e(intpoints)'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))
  grab_s <- function(k) sub(paste0(k, "="), "", regmatches(out, regexpr(paste0(k, "=\\S+"), out)))

  expect_equal(grab_s("BASE_W"), "2")
  expect_equal(grab_s("BASE_R"), "2")
  expect_equal(grab("MW_1"), grab("MR_1"), tolerance = 1e-6)
  expect_equal(grab("MW_2"), grab("MR_2"), tolerance = 1e-6)
  expect_equal(grab("MW_3"), grab("MR_3"), tolerance = 1e-6)
  # Unweighted margins differ from weighted margins (since alt 2 has weight 3 and higher z)
  expect_true(abs(grab("MU_2") - grab("MW_2")) > 0.05)
  expect_equal(grab("IP_W"), grab("IP_R"))
  expect_equal(grab("IW_ROB_RC"), 198)
  expect_equal(grab("IW_CL_RC"), 198)
})

test_that("ranks exclude all-tied/all-incomplete, nlogit rejects unknown opts, unsorted scores, cov formatting", {
  set.seed(1010)
  rk_rows <- list()
  for (i in 1:35) {
    x <- rnorm(3)
    if (i == 1) {
      rk <- c(1, 0, 0)
    } else if (i == 34) {
      rk <- c(0, 0, 0)
    } else if (i == 35) {
      rk <- c(2, 2, 2)
    } else {
      rk <- rank(0.6 * x + rnorm(3, sd = 0.8))
    }
    rk_rows[[i]] <- data.frame(id = i, alt = 1:3, rk = rk, x = x)
  }
  df_rk <- do.call(rbind, rk_rows)

  ch_rows <- list()
  for (i in 1:60) {
    x <- rnorm(3)
    u <- 0.8 * x + rnorm(3, sd = 0.8)
    ch <- as.integer(1:3 == which.max(u))
    # Unsorted alternative order within each case: 3, 2, 1
    ch_rows[[i]] <- data.frame(
      id = i,
      alt = c(3L, 2L, 1L),
      choice = ch[c(3L, 2L, 1L)],
      x = x[c(3L, 2L, 1L)],
      nest = c(2L, 1L, 1L),
      z = rnorm(1),
      very_long_var_one = x[c(3L, 2L, 1L)],
      very_long_var_two = rnorm(3)
    )
  }
  df_ch <- do.call(rbind, ch_rows)

  workdir <- tempfile("cm_oracle_r2misc_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_rk <- file.path(workdir, "rk.dta")
  dta_ch <- file.path(workdir, "ch.dta")
  dta_sc <- file.path(workdir, "sc_out.dta")
  haven::write_dta(df_rk, dta_rk)
  haven::write_dta(df_ch, dta_ch)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_rk),
    "cmset id alt",
    "cmsample x, choice(rk) ranks",
    'display "CS_NC=" r(nc_included)',
    "cmrologit rk x, incomplete(0) nolog",
    'display "ROL_NC=" e(N_case)',
    "cmroprobit rk x, incomplete(0) intpoints(60) nolog",
    'display "ROP_NC=" e(N_case)',
    sprintf('use "%s", clear', dta_ch),
    "capture nlogit choice x || nest: z, bogusbranch || alt:, case(id)",
    'display "NL_BADB_RC=" _rc',
    "capture nlogit choice x || nest: z || alt:, case(id) bogusopt",
    'display "NL_BADA_RC=" _rc',
    "nlogit choice x || nest: z || alt:, case(id) level(90) nolog",
    "cmset id alt",
    "cmclogit choice x, basealternative(1) nolog",
    "predict sc*, scores",
    sprintf('save "%s", replace', dta_sc),
    'display "COV_TBL_START"',
    "cmmixlogit choice, random(very_long_var_one very_long_var_two, correlated) corrmetric(covariance) intpoints(40) nolog",
    'display "COV_TBL_END"'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  expect_equal(grab("CS_NC"), 33)
  expect_equal(grab("ROL_NC"), 33)
  expect_equal(grab("ROP_NC"), 33)
  expect_equal(grab("NL_BADB_RC"), 198)
  expect_equal(grab("NL_BADA_RC"), 198)

  sc_df <- haven::read_dta(dta_sc)
  first_rows <- seq(1L, nrow(sc_df), by = 3L)
  expect_true(all(!is.na(sc_df$sc1[first_rows])))
  expect_true(all(is.na(sc_df$sc1[-first_rows])))
  expect_true(all(sc_df$alt[first_rows] == 3L))

  tbl_txt <- sub("(?s).*COV_TBL_START\\s*", "", out, perl = TRUE)
  tbl_txt <- sub("(?s)COV_TBL_END.*", "", tbl_txt, perl = TRUE)
  tbl_txt <- sub("(?s).*?(?=/Normal\\s*\\|)", "", tbl_txt, perl = TRUE)
  tbl_lines <- strsplit(tbl_txt, "\n", fixed = TRUE)[[1]]
  pipe_lines <- grep("\\|", tbl_lines, value = TRUE)
  expect_true(length(pipe_lines) >= 4)
  for (ln in pipe_lines) {
    lhs <- sub("\\|.*$", "", ln)
    expect_lte(nchar(lhs), 16L, label = ln)
  }
  var_lines <- grep("^\\s*var\\(", tbl_lines, value = TRUE)
  expect_true(length(var_lines) >= 2)
  has_pos_ci <- FALSE
  for (vl in var_lines) {
    rhs <- trimws(sub("^[^|]*\\|", "", vl))
    nums <- as.numeric(strsplit(rhs, "\\s+")[[1]])
    if (length(nums) >= 4 && is.finite(nums[1]) && nums[1] > 0 && is.finite(nums[2]) && nums[2] > 0) {
      expect_true(nums[3] > 0, info = vl)
      has_pos_ci <- TRUE
    }
  }
  expect_true(has_pos_ci)
})

test_that("nlogit altwise drops only missing rows, and cmrologit/nlogit compute weighted e(alt_avg)", {
  set.seed(1111)
  aw_rows <- list()
  for (i in 1:40) {
    x <- rnorm(3)
    u <- 0.8 * x + rnorm(3, sd = 0.7)
    ch <- as.integer(1:3 == which.max(u))
    if (i == 1) {
      # Unchosen row missing
      un <- which(ch == 0L)[1]
      x[un] <- NA_real_
    } else if (i == 2) {
      # Chosen row missing
      cp <- which(ch == 1L)[1]
      x[cp] <- NA_real_
    }
    aw_rows[[i]] <- data.frame(id = i, alt = 1:3, choice = ch, x = x, nest = c(1L, 1L, 2L), z = rnorm(1))
  }
  df_aw <- do.call(rbind, aw_rows)

  unb_rows <- list()
  for (i in 1:20) {
    k <- if (i <= 10) 3L else 4L
    w <- if (i <= 10) 1L else 3L
    x <- rnorm(k)
    u <- 0.7 * x + rnorm(k, sd = 0.7)
    ch <- as.integer(seq_len(k) == which.max(u))
    rk <- rank(u)
    nest <- if (k == 3L) c(1L, 1L, 2L) else c(1L, 1L, 2L, 2L)
    unb_rows[[i]] <- data.frame(id = i, alt = seq_len(k), choice = ch, rk = rk, x = x, nest = nest, z = rnorm(1), w = w)
  }
  df_unb <- do.call(rbind, unb_rows)

  workdir <- tempfile("cm_oracle_aw_wt_")
  dir.create(workdir)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  dta_aw <- file.path(workdir, "aw.dta")
  dta_unb <- file.path(workdir, "unb.dta")
  haven::write_dta(df_aw, dta_aw)
  haven::write_dta(df_unb, dta_unb)
  do_file <- file.path(workdir, "run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_aw),
    "nlogit choice x || nest: z, base(2) || alt:, case(id) nolog",
    'display "CW_NC=" e(N_case)',
    'display "CW_N=" e(N)',
    "nlogit choice x || nest: z, base(2) || alt:, case(id) altwise nolog",
    'display "AW_NC=" e(N_case)',
    'display "AW_N=" e(N)',
    sprintf('use "%s", clear', dta_unb),
    "cmset id alt",
    "cmrologit rk x [fw=w], nolog",
    'display "RO_N=" e(N)',
    'display "RO_NC=" e(N_case)',
    'display "RO_AVG=" %16.10f e(alt_avg)',
    "nlogit choice x [fw=w] || nest: z, base(2) || alt:, case(id) nolog",
    'display "NL_N=" e(N)',
    'display "NL_NC=" e(N_case)',
    'display "NL_AVG=" %16.10f e(alt_avg)'
  ), do_file)

  res <- run_dodo(do_file, workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = paste(res$output, collapse = "\n"))
  out <- paste(res$output, collapse = "\n")
  grab <- function(k) as.numeric(sub(paste0(k, "=\\s*"), "", regmatches(out, regexpr(paste0(k, "=\\s*[-0-9.eE+]+"), out))))

  expect_equal(grab("CW_NC"), 38)
  expect_equal(grab("CW_N"), 38 * 3)
  expect_equal(grab("AW_NC"), 39)
  expect_equal(grab("AW_N"), 38 * 3 + 2)
  expect_equal(grab("RO_N"), 150)
  expect_equal(grab("RO_NC"), 40)
  expect_equal(grab("RO_AVG"), 3.75, tolerance = 1e-10)
  expect_equal(grab("NL_N"), 150)
  expect_equal(grab("NL_NC"), 40)
  expect_equal(grab("NL_AVG"), 3.75, tolerance = 1e-10)
})
