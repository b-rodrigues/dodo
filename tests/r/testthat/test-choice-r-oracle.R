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
    'display "CS_N=" r(N_cases)',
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
