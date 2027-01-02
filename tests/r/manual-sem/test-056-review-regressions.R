# Comprehensive regression tests for the [SEM] review fixes across sem, gsem,
# postestimation, survey integration, .ster persistence, and ssd.

run_synth_example <- function(code, datasets, env = parent.frame()) {
  wd <- tempfile("dodo-sem-reg-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  for (nm in names(datasets)) {
    haven::write_dta(datasets[[nm]], file.path(wd, paste0(nm, ".dta")))
  }
  script_path <- file.path(wd, "test.do")
  writeLines(code, script_path)
  rhea::run_dodo(
    script = script_path,
    workdir = wd,
    quiet = FALSE,
    extra_args = "--allow-gui-noop"
  )
}

test_that("svy: sem and svy, subpop(): sem preserve full-design df_r and t inference", {
  set.seed(123)
  n <- 80L
  df <- data.frame(
    strata = rep(1:2, each = 40L),
    psu = rep(1:8, each = 10L),
    pw = runif(n, 0.8, 2.5),
    sub = as.numeric(rep(1:8, each = 10L) != 8L), # PSU 8 has zero subpop obs
    x = rnorm(n)
  )
  df$y <- 1.2 + 0.8 * df$x + rnorm(n, sd = 0.7)

  res <- run_synth_example(
    c(
      'use "svy_sem.dta", clear',
      "svyset psu [pweight=pw], strata(strata)",
      "sem (y <- x)",
      'display "OIM_SE=" %12.8f _se[y:x]',
      "svy: sem (y <- x)",
      'display "SVY_PFX=" e(prefix)',
      'display "SVY_VCE=" e(vce)',
      'display "SVY_STR=" e(N_strata)',
      'display "SVY_PSU=" e(N_psu)',
      'display "SVY_DFR=" e(df_r)',
      'display "SVY_SE=" %12.8f _se[y:x]',
      "matrix RT = r(table)",
      'display "SVY_RTDF=" el(RT, 7, 1)',
      "svy, subpop(sub): sem (y <- x)",
      'display "SUB_STR=" e(N_strata)',
      'display "SUB_PSU=" e(N_psu)',
      'display "SUB_DFR=" e(df_r)',
      "capture svy: sem (y <- x), vce(robust)",
      'display "RC_SVY_VCE=" _rc',
      "capture svy: sem (y <- x) [pw=pw]",
      'display "RC_SVY_WT=" _rc'
    ),
    list(svy_sem = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "SVY_PFX"), "svy")
  expect_identical(manual_tag(res, "SVY_VCE"), "linearized")
  expect_manual_num_approx(res, "SVY_STR", 2, tol = 0)
  expect_manual_num_approx(res, "SVY_PSU", 8, tol = 0)
  expect_manual_num_approx(res, "SVY_DFR", 6, tol = 0)
  expect_manual_num_approx(res, "SVY_RTDF", 6, tol = 0)
  expect_true(abs(manual_num(res, "SVY_SE") - manual_num(res, "OIM_SE")) > 1e-4)
  # Full-design strata/PSU/df_r preserved even when PSU 8 has zero subpop observations
  expect_manual_num_approx(res, "SUB_STR", 2, tol = 0)
  expect_manual_num_approx(res, "SUB_PSU", 8, tol = 0)
  expect_manual_num_approx(res, "SUB_DFR", 6, tol = 0)
  expect_manual_num_approx(res, "RC_SVY_VCE", 198, tol = 0)
  expect_manual_num_approx(res, "RC_SVY_WT", 198, tol = 0)
})

test_that("svy: gsem uses linearized VCE and rejects vce()/weights", {
  set.seed(456)
  n <- 90L
  df <- data.frame(
    strata = rep(1:3, each = 30L),
    psu = rep(1:9, each = 10L),
    pw = runif(n, 0.5, 2.0),
    sub = as.numeric(rep(1:9, each = 10L) != 9L), # PSU 9 has zero subpop obs
    x = rnorm(n)
  )
  p <- plogis(-0.2 + 0.9 * df$x)
  df$yb <- rbinom(n, 1L, p)

  res <- run_synth_example(
    c(
      'use "svy_gsem.dta", clear',
      "svyset psu [pweight=pw], strata(strata)",
      "gsem (yb <- x), logit",
      'display "OIM_SE=" %12.8f _se[yb:x]',
      "svy: gsem (yb <- x), logit",
      'display "GSVY_PFX=" e(prefix)',
      'display "GSVY_VCE=" e(vce)',
      'display "GSVY_DFR=" e(df_r)',
      'display "GSVY_SE=" %12.8f _se[yb:x]',
      "matrix GRT = r(table)",
      'display "GSVY_RTDF=" el(GRT, 7, 1)',
      "svy, subpop(sub): gsem (yb <- x), logit",
      'display "GSUB_STR=" e(N_strata)',
      'display "GSUB_PSU=" e(N_psu)',
      'display "GSUB_DFR=" e(df_r)',
      "capture svy: gsem (yb <- x), logit vce(robust)",
      'display "RC_GSVY_VCE=" _rc',
      "capture svy: gsem (yb <- x) [pw=pw], logit",
      'display "RC_GSVY_WT=" _rc'
    ),
    list(svy_gsem = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "GSVY_PFX"), "svy")
  expect_identical(manual_tag(res, "GSVY_VCE"), "linearized")
  expect_manual_num_approx(res, "GSVY_DFR", 6, tol = 0)
  expect_manual_num_approx(res, "GSVY_RTDF", 6, tol = 0)
  expect_true(abs(manual_num(res, "GSVY_SE") - manual_num(res, "OIM_SE")) > 1e-4)
  # Full-design strata/PSU/df_r preserved even when PSU 9 has zero subpop observations
  expect_manual_num_approx(res, "GSUB_STR", 3, tol = 0)
  expect_manual_num_approx(res, "GSUB_PSU", 9, tol = 0)
  expect_manual_num_approx(res, "GSUB_DFR", 6, tol = 0)
  expect_manual_num_approx(res, "RC_GSVY_VCE", 198, tol = 0)
  expect_manual_num_approx(res, "RC_GSVY_WT", 198, tol = 0)
})

test_that("sem x1-x4 range, xconditional, covstructure, weights, constraints, from, and margins", {
  set.seed(789)
  n <- 120L
  df <- data.frame(x = rnorm(n), z = rbinom(n, 1L, 0.5))
  df$m <- 0.5 + 0.7 * df$x + rnorm(n, sd = 0.5)
  df$y <- 1.0 + 0.8 * df$m + 0.3 * df$x + rnorm(n, sd = 0.5)
  df$y1 <- 0.5 + 0.6 * df$x + rnorm(n, sd = 0.6)
  df$y2 <- 0.2 + 0.4 * df$x + rnorm(n, sd = 0.6)
  df$y3 <- -0.1 + 0.5 * df$x + rnorm(n, sd = 0.6)
  df$y4 <- 0.3 + 0.3 * df$x + rnorm(n, sd = 0.6)
  df$w <- runif(n, 0.5, 2.0)

  res <- run_synth_example(
    c(
      'use "sem_reg.dta", clear',
      # 1. x1-x4 range expansion preserves variables in e(oyvars)
      "sem (y1-y4 <- x)",
      'display "OYVARS=" e(oyvars)',
      # 2. xconditional vs noxconditional
      "sem (y <- x)",
      'display "XC_FLAG=" e(xconditional)',
      "matrix VX = e(V)",
      'display "XC_SE_MX=" el(VX, 3, 3)',
      "sem (y <- x), noxconditional",
      'display "NXC_FLAG=" e(xconditional)',
      "matrix VNX = e(V)",
      'display "NXC_SE_MX=" el(VNX, 3, 3)',
      # 3. Mediated margins: dydx(x) must include indirect path m -> y
      "sem (y <- m x) (m <- x)",
      'display "B_YX=" _b[y:x]',
      'display "B_YM=" _b[y:m]',
      'display "B_MX=" _b[m:x]',
      "margins, predict(outcome(y)) dydx(x)",
      "matrix MB = r(b)",
      'display "MARG_TOT=" el(MB, 1, 1)',
      # 4. Predict non-first xb(y3), double, if qualifier
      "sem (y1-y4 <- x)",
      "predict double py3 if z == 1, xb(y3)",
      "summarize py3",
      'display "PY3_N=" r(N)',
      "count if z == 1",
      'display "Z1_N=" r(N)',
      # 5. covstructure exchangeable on e._OEn and reject pattern
      "sem (y1 y2 y3 <- x), covstructure(e._OEn, exchangeable)",
      'display "EXCH_LL=" %12.4f e(ll)',
      "capture sem (y1 y2 <- x), covstructure(e._OEn, pattern(1))",
      'display "RC_PAT=" _rc',
      # 6. General linear constraint and weight error
      "constraint define 1 2*_b[y1:x] = _b[y2:x]",
      "sem (y1 y2 <- x), constraints(1)",
      'display "C_B1=" _b[y1:x]',
      'display "C_B2=" _b[y2:x]',
      "capture sem (y1 <- x) [foo=w]",
      'display "RC_BADWT=" _rc',
      # 7. Newly populated e() metadata
      "sem (y <- x) (m <- x)",
      'display "HAS_DFB=" e(df_b)',
      'display "HAS_DFS=" e(df_s)',
      'display "HAS_NMISS=" e(N_missing)',
      "matrix VM = e(V_modelbased)",
      'display "VM_R=" rowsof(VM)',
      "matrix GG = e(gradient)",
      'display "GG_C=" colsof(GG)',
      # 8. .ster save/use round-trip
      "estimates save sem_rt.ster, replace",
      "estimates clear",
      "estimates use sem_rt.ster",
      'display "STER_CMD=" e(cmd)',
      'display "STER_N=" e(N)'
    ),
    list(sem_reg = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_match(manual_tag(res, "OYVARS"), "y1 y2 y3 y4")
  expect_identical(manual_tag(res, "XC_FLAG"), "1")
  expect_manual_num_approx(res, "XC_SE_MX", 0, tol = 1e-12)
  expect_true(manual_num(res, "NXC_SE_MX") > 0)
  total_expected <- manual_num(res, "B_YX") + manual_num(res, "B_YM") * manual_num(res, "B_MX")
  expect_manual_num_approx(res, "MARG_TOT", total_expected, tol = 1e-4)
  expect_manual_num_approx(res, "PY3_N", manual_num(res, "Z1_N"), tol = 0)
  expect_true(is.finite(manual_num(res, "EXCH_LL")))
  expect_manual_num_approx(res, "RC_PAT", 198, tol = 0)
  expect_manual_num_approx(res, "C_B2", 2 * manual_num(res, "C_B1"), tol = 1e-5)
  expect_manual_num_approx(res, "RC_BADWT", 198, tol = 0)
  expect_true(is.finite(manual_num(res, "HAS_DFB")))
  expect_true(is.finite(manual_num(res, "HAS_DFS")))
  expect_manual_num_approx(res, "HAS_NMISS", 0, tol = 0)
  expect_true(manual_num(res, "VM_R") > 0)
  expect_true(manual_num(res, "GG_C") > 0)
  expect_identical(manual_tag(res, "STER_CMD"), "sem")
  expect_manual_num_approx(res, "STER_N", n, tol = 0)
})

test_that("gsem cov(e.y1*e.y2), binomial trials, beta, pointmass, vce, constraints, margins, and .ster", {
  set.seed(321)
  n <- 100L
  x <- rnorm(n)
  e1 <- rnorm(n)
  e2 <- 0.6 * e1 + 0.8 * rnorm(n)
  trials <- sample(5:10, n, replace = TRUE)
  ybin <- rbinom(n, trials, plogis(0.1 + 0.5 * x))
  ybeta <- pmin(pmax(plogis(-0.2 + 0.4 * x + rnorm(n, sd = 0.4)), 0.02), 0.98)
  yord <- as.integer(cut(0.5 * x + rnorm(n), breaks = c(-Inf, -0.5, 0.5, Inf)))
  df <- data.frame(
    x = x,
    y1 = 1 + 0.5 * x + e1,
    y2 = -1 + 0.7 * x + e2,
    trials = trials,
    ybin = ybin,
    ybeta = ybeta,
    yord = yord,
    grp = rep(1:2, each = n / 2L),
    cid = rep(1:10, each = n / 10L),
    w = runif(n, 0.5, 2.0)
  )

  res <- run_synth_example(
    c(
      'use "gsem_reg.dta", clear',
      # 1. SUR Gaussian correlated errors
      "gsem (y1 <- x) (y2 <- x), cov(e.y1*e.y2)",
      'display "SUR_COV=" %12.6f _b[/cov(e.y1,e.y2)]',
      # 2. Binomial(trials) and mu vs pr prediction
      "gsem (ybin <- x), family(binomial trials) link(logit)",
      "predict p_pr, pr",
      "predict p_mu, mu",
      "summarize p_pr",
      'display "PPR_MAX=" r(max)',
      "summarize p_mu",
      'display "PMU_MAX=" r(max)',
      # 3. Beta family works; pointmass rejected with r(198)
      "gsem (ybeta <- x), family(beta) link(logit)",
      'display "BETA_LL=" %12.4f e(ll)',
      "capture gsem (y1 <- x), family(pointmass)",
      'display "RC_PM=" _rc',
      # 4. vce(robust) / vce(cluster) / vce(opg) differ from OIM
      "gsem (y1 <- x)",
      'display "GOIM_SE=" %12.8f _se[y1:x]',
      "gsem (y1 <- x), vce(robust)",
      'display "GROB_SE=" %12.8f _se[y1:x]',
      'display "GROB_VCE=" e(vce)',
      "gsem (y1 <- x), vce(cluster cid)",
      'display "GCL_NC=" e(N_clust)',
      # 5. Ordinal pr & margins
      "gsem (yord <- x), ologit",
      "predict op1 op2 op3, pr",
      "generate opsum = op1 + op2 + op3",
      "summarize opsum",
      'display "OPSUM_M=" %12.6f r(mean)',
      "margins, predict(outcome(2))",
      "matrix OM = r(b)",
      'display "ORD_M2=" %12.6f el(OM, 1, 1)',
      # 6. gsem e() metadata & .ster round-trip
      'display "GE_FAM=" e(family1)',
      'display "GE_LNK=" e(link1)',
      'display "GE_INT=" e(intmethod)',
      'display "GE_K=" e(k)',
      "estimates save gsem_rt.ster, replace",
      "estimates clear",
      "estimates use gsem_rt.ster",
      'display "GSTER_CMD=" e(cmd)',
      'display "GSTER_N=" e(N)'
    ),
    list(gsem_reg = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "SUR_COV") > 0.2)
  expect_true(manual_num(res, "PPR_MAX") <= 1.0 && manual_num(res, "PPR_MAX") > 0.0)
  expect_true(manual_num(res, "PMU_MAX") > 1.5)
  expect_true(is.finite(manual_num(res, "BETA_LL")))
  expect_manual_num_approx(res, "RC_PM", 198, tol = 0)
  expect_identical(manual_tag(res, "GROB_VCE"), "robust")
  expect_true(abs(manual_num(res, "GROB_SE") - manual_num(res, "GOIM_SE")) > 1e-5)
  expect_manual_num_approx(res, "GCL_NC", 10, tol = 0)
  expect_manual_num_approx(res, "OPSUM_M", 1.0, tol = 1e-5)
  expect_true(manual_num(res, "ORD_M2") > 0 && manual_num(res, "ORD_M2") < 1)
  expect_identical(manual_tag(res, "GE_FAM"), "ordinal")
  expect_identical(manual_tag(res, "GE_LNK"), "logit")
  expect_identical(manual_tag(res, "GE_INT"), "mvaghermite")
  expect_true(manual_num(res, "GE_K") >= 3)
  expect_identical(manual_tag(res, "GSTER_CMD"), "gsem")
  expect_manual_num_approx(res, "GSTER_N", n, tol = 0)
})

test_that("sem postestimation (ginvariant score, teffects V_total, residuals sres_cov, stdize guard) and ssd fixes", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "generate x = mpg",
      "generate m = weight",
      "generate y = price",
      "sem (y <- m x) (m <- x)",
      "estat teffects, standardized nodirect",
      "matrix VT = r(V_total)",
      'display "VT_R=" rowsof(VT)',
      'display "VT_C=" colsof(VT)',
      "estat residuals, standardized",
      "matrix NR = r(nres_cov)",
      "matrix SR = r(sres_cov)",
      'display "NR_11=" el(NR, 1, 1)',
      'display "SR_11=" el(SR, 1, 1)',
      "capture estat stdize: regress price mpg",
      'display "RC_STDZ=" _rc',
      # ssd build r(4) guard on modified data & bad option r(198)
      "capture ssd build mpg weight price",
      'display "RC_SSD4=" _rc',
      "capture ssd build mpg weight price, clear badopt",
      'display "RC_SSD198=" _rc',
      "ssd build mpg weight price, clear",
      "rename mpg mpg_new",
      "ssd repair",
      "ssd describe",
      'display "SSD_V1=" r(v1)',
      # ssd set cov (mata)
      "ssd init a b",
      "ssd set obs 50",
      "mata: M = (1, 0.3 \\ 0.3, 1)",
      "ssd set cov (mata) M",
      "ssd status",
      'display "SSD_COMP=" r(complete)'
    ),
    data = "auto2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "VT_R", manual_num(res, "VT_C"), tol = 0)
  expect_manual_num_approx(res, "RC_STDZ", 198, tol = 0)
  expect_manual_num_approx(res, "RC_SSD4", 4, tol = 0)
  expect_manual_num_approx(res, "RC_SSD198", 198, tol = 0)
  expect_identical(manual_tag(res, "SSD_V1"), "mpg_new")
  expect_manual_num_approx(res, "SSD_COMP", 1, tol = 0)
})

test_that("estat ginvariant computes real LM score tests on constrained multi-group params", {
  set.seed(111)
  n <- 120L
  g <- rep(1:2, each = n / 2L)
  x <- rnorm(n)
  y <- ifelse(g == 1L, 0.5 + 0.5 * x, 1.5 + 1.4 * x) + rnorm(n, sd = 0.6)
  df <- data.frame(g = g, x = x, y = y)

  res <- run_synth_example(
    c(
      'use "ginv.dta", clear',
      "sem (y <- x), group(g)",
      "estat ginvariant",
      "matrix SP = r(score_pclass)",
      'display "SP_R=" rowsof(SP)',
      'display "SP_C=" colsof(SP)',
      'display "SP_CHI1=" %12.6f el(SP, 1, 1)',
      'display "SP_P1=" %12.6f el(SP, 1, 3)',
      'display "SP_CHI2=" %12.6f el(SP, 2, 1)',
      'display "SP_P2=" %12.6f el(SP, 2, 3)'
    ),
    list(ginv = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "SP_R") >= 1)
  expect_true(manual_num(res, "SP_C") == 3)
  chi1 <- manual_num(res, "SP_CHI1")
  p1 <- manual_num(res, "SP_P1")
  expect_true(is.finite(chi1) && chi1 > 0, info = res$output)
  expect_true(is.finite(p1) && p1 >= 0 && p1 <= 1, info = res$output)
})

test_that("gsem LCA/LPA postestimation: off-diagonal r(V), estat lcgof empty-cell & r(321), lcstats Imhof", {
  set.seed(222)
  n <- 200L
  cls <- sample(1:3, n, replace = TRUE, prob = c(0.4, 0.35, 0.25))
  probs <- rbind(
    c(0.85, 0.80, 0.15, 0.20),
    c(0.15, 0.20, 0.85, 0.80),
    c(0.80, 0.15, 0.80, 0.15)
  )
  u <- sapply(1:4, function(j) rbinom(n, 1L, probs[cls, j]))
  df <- data.frame(
    u1 = u[, 1], u2 = u[, 2], u3 = u[, 3], u4 = u[, 4],
    y1 = rnorm(n, mean = ifelse(cls == 1L, -1, 1)),
    y2 = rnorm(n, mean = ifelse(cls == 2L, 1, -1))
  )

  res <- run_synth_example(
    c(
      'use "lca_reg.dta", clear',
      "gsem (u1 u2 u3 u4 <- ), logit lclass(C 2)",
      "estimates store lca2",
      "gsem (u1 u2 u3 u4 <- ), logit lclass(C 3)",
      "estimates store lca3",
      "estat lcprob",
      "matrix VL = r(V)",
      'display "VL_12=" %14.10f el(VL, 1, 2)',
      "estat lcgof",
      'display "LCG_P=" %12.8f r(chi2_p)',
      'display "EX_LCS"',
      "lcstats lca2 lca3, noshownames results(k_classes ll df p_vlmr p_lmr)",
      'display "EX_LCS_END"',
      "gsem (y1 y2 <- ), lclass(C 2)",
      "capture estat lcgof",
      'display "RC_LCGOF_GAUSS=" _rc'
    ),
    list(lca_reg = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "VL_12")) && abs(manual_num(res, "VL_12")) > 1e-8, info = res$output)
  lcg_p <- manual_num(res, "LCG_P")
  expect_true(is.finite(lcg_p) && lcg_p > 0 && lcg_p <= 1, info = res$output)
  lcs <- manual_section(res, "EX_LCS", "EX_LCS_END")
  c3_line <- grep("^\\s*3\\s+", lcs$lines, value = TRUE)
  expect_true(length(c3_line) >= 1L, info = lcs$output)
  c3_nums <- as.numeric(regmatches(c3_line[1], gregexpr("-?[0-9]+\\.?[0-9]*", c3_line[1]))[[1]])
  expect_true(length(c3_nums) >= 5L && is.finite(c3_nums[4]) && c3_nums[4] >= 0 && c3_nums[4] <= 1,
              info = paste("c3 line:", c3_line[1]))
  expect_true(is.finite(c3_nums[5]) && c3_nums[5] >= 0 && c3_nums[5] <= 1,
              info = paste("c3 line:", c3_line[1]))
  expect_manual_num_approx(res, "RC_LCGOF_GAUSS", 321, tol = 0)
})

test_that("gsem RHS range, 3-way ##, constraints(), [pw=w], byparm order, and q=2 laplace", {
  set.seed(333)
  n <- 120L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  g1 <- rbinom(n, 1L, 0.5)
  g2 <- rbinom(n, 1L, 0.5)
  grp <- rep(1:2, each = n / 2L)
  l1 <- rnorm(n)
  l2 <- rnorm(n)
  df <- data.frame(
    x1 = x1, x2 = x2, x3 = x3,
    g1 = g1, g2 = g2, grp = grp,
    w = runif(n, 0.5, 2.0),
    y1 = 0.5 + 0.6 * x1 - 0.3 * x2 + 0.4 * x3 + rnorm(n, sd = 0.7),
    u1 = rbinom(n, 1L, plogis(0.7 * l1)),
    u2 = rbinom(n, 1L, plogis(0.7 * l1)),
    u3 = rbinom(n, 1L, plogis(0.7 * l2)),
    u4 = rbinom(n, 1L, plogis(0.7 * l2))
  )

  res <- run_synth_example(
    c(
      'use "gsem_opts.dta", clear',
      # 1. RHS varlist range expansion
      "gsem (y1 <- x1-x3)",
      'display "RHS_RNG_K=" e(k)',
      # 2. 3-way factorial expansion
      "gsem (y1 <- i.g1##i.g2##c.x1)",
      'display "FAC3_LL=" %12.4f e(ll)',
      # 3. constraints() + undefined constraint r(111)
      "constraint define 2 _b[y1:x1] = _b[y1:x2]",
      "gsem (y1 <- x1 x2), constraints(2)",
      'display "GC_B1=" %12.8f _b[y1:x1]',
      'display "GC_B2=" %12.8f _b[y1:x2]',
      "capture gsem (y1 <- x1), constraints(999)",
      'display "RC_GC999=" _rc',
      # 4. [pw=w] implies robust VCE
      "gsem (y1 <- x1)",
      'display "PW_OIM_SE=" %12.8f _se[y1:x1]',
      "gsem (y1 <- x1) [pw=w]",
      'display "PW_VCE=" e(vce)',
      'display "PW_SE=" %12.8f _se[y1:x1]',
      # 5. byparm groups x1 rows across groups before _cons
      'display "BYP_START"',
      "gsem (y1 <- x1), group(grp) byparm",
      'display "BYP_END"',
      # 6. q = 2 intmethod(laplace)
      "gsem (u1 u2 <- L1) (u3 u4 <- L2), logit intmethod(laplace)",
      'display "LAP2_LL=" %12.4f e(ll)'
    ),
    list(gsem_opts = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "RHS_RNG_K") >= 5)
  expect_true(is.finite(manual_num(res, "FAC3_LL")))
  expect_manual_num_approx(res, "GC_B1", manual_num(res, "GC_B2"), tol = 1e-5)
  expect_manual_num_approx(res, "RC_GC999", 111, tol = 0)
  expect_identical(manual_tag(res, "PW_VCE"), "robust")
  expect_true(abs(manual_num(res, "PW_SE") - manual_num(res, "PW_OIM_SE")) > 1e-5)

  byp <- manual_section(res, "BYP_START", "BYP_END")
  x1_idx <- grep("#c\\.x1\\b", byp$lines)
  cons_idx <- grep("^\\s*[12](bn)?\\.grp\\s+\\|", byp$lines)
  expect_true(length(x1_idx) == 2L && length(cons_idx) == 2L && max(x1_idx) < min(cons_idx),
              info = byp$output)

  expect_true(is.finite(manual_num(res, "LAP2_LL")))
})

test_that("v2 review regressions: CFA ginvariant, mlogit postest, factor dydx, lclass default predict, multi-latent margins, 1-vs-2 lcstats, cov+latent r(198), fweight e(N), ssd group rename, full .ster", {
  set.seed(444)
  n <- 180L
  g <- rep(1:2, each = n / 2L)
  f <- rnorm(n, mean = ifelse(g == 1L, 0.0, 0.6), sd = 1.0)
  x <- rnorm(n)
  g1 <- rbinom(n, 1L, 0.5)
  # 3-level multinomial outcome
  lp2 <- -0.3 + 0.8 * x
  lp3 <- 0.2 - 0.7 * x
  denom <- 1 + exp(lp2) + exp(lp3)
  probs <- cbind(1 / denom, exp(lp2) / denom, exp(lp3) / denom)
  ycat <- vapply(seq_len(n), function(i) sample(1:3, 1L, prob = probs[i, ]), integer(1))
  # 2-class binary LCA
  cls <- rbinom(n, 1L, 0.45) + 1L
  l1 <- rnorm(n)
  l2 <- rnorm(n)
  df <- data.frame(
    g = g,
    g1 = g1,
    x = x,
    fw = sample(1:3, n, replace = TRUE),
    ycat = ycat,
    y1 = f + rnorm(n, sd = 0.6),
    y2 = ifelse(g == 1L, 0.8, 1.8) * f + 0.5 * g + rnorm(n, sd = 0.6),
    y3 = 1.1 * f + rnorm(n, sd = 0.6),
    u1 = rbinom(n, 1L, ifelse(cls == 1L, 0.8, 0.2)),
    u2 = rbinom(n, 1L, ifelse(cls == 1L, 0.75, 0.25)),
    u3 = rbinom(n, 1L, ifelse(cls == 1L, 0.2, 0.8)),
    um = rbinom(n, 1L, plogis(0.2 + 0.9 * l1 + 0.8 * l2 + 0.5 * x)),
    yg = 0.5 + 0.7 * g1 + rnorm(n, sd = 0.7)
  )

  res <- run_synth_example(
    c(
      'use "v2_reg.dta", clear',
      # 1. Multi-group CFA estat ginvariant (fixed loading anchor @1 must NOT crush score chi2)
      "sem (F -> y1 y2 y3), group(g)",
      "estat ginvariant",
      "matrix SP_CFA = r(score_pclass)",
      'display "CFA_SP_R=" rowsof(SP_CFA)',
      'display "CFA_SP_MAX=" %12.4f max(el(SP_CFA,1,1), el(SP_CFA,2,1))',
      'display "CFA_SP_P1=" %12.6f el(SP_CFA,1,3)',
      # 2. gsem ..., mlogit predict & margins (composite predict(...) and top-level outcome())
      "gsem (ycat <- x), mlogit",
      "predict mp1 mp2 mp3, pr",
      "generate mpsum = mp1 + mp2 + mp3",
      "summarize mpsum",
      'display "MP_SUM=" %12.6f r(mean)',
      "summarize mp2",
      'display "MP2_M=" %12.6f r(mean)',
      "summarize mp3",
      'display "MP3_M=" %12.6f r(mean)',
      "predict mp2_only, pr outcome(2)",
      "generate mp2_diff = abs(mp2_only - mp2)",
      "summarize mp2_diff",
      'display "MP2_DIFF=" %12.8f r(max)',
      "margins, predict(pr outcome(2))",
      "matrix MM2 = r(b)",
      'display "MM2_V=" %12.6f el(MM2, 1, 1)',
      "margins, outcome(3)",
      "matrix MM3 = r(b)",
      'display "MM3_V=" %12.6f el(MM3, 1, 1)',
      # 3. Factor dydx() discrete difference
      "gsem (yg <- i.g1)",
      "margins, dydx(g1)",
      "matrix DG = r(b)",
      'display "DYDX_G1=" %12.6f el(DG, 1, 1)',
      # 4. Default predict after gsem lclass() weights across classes (differs from class(1))
      "gsem (u1 u2 u3 <- ), logit lclass(C 2)",
      "predict plca_marg, mu outcome(u1)",
      "predict plca_c1, mu outcome(u1) class(1)",
      "summarize plca_marg",
      'display "PLCA_M=" %12.6f r(mean)',
      "summarize plca_c1",
      'display "PLCA_C1=" %12.6f r(mean)',
      # 5. estat lcgof rejects class_rhs with r(321)
      "gsem (u1 u2 <- ) (C <- x), logit lclass(C 2)",
      "capture estat lcgof",
      'display "RC_LCGOF_CRHS=" _rc',
      # 6. 1-class vs 2-class lcstats VLMR/LMR
      "gsem (u1 u2 u3 <- ), logit lclass(C 1)",
      "estimates store lc1_mod",
      "gsem (u1 u2 u3 <- ), logit lclass(C 2)",
      "estimates store lc2_mod",
      'display "LCS12_START"',
      "lcstats lc1_mod lc2_mod, noshownames results(k_classes ll df p_vlmr p_lmr)",
      'display "LCS12_END"',
      # 7. cov(e.y1*e.y2) with continuous latent rejected with r(198)
      "capture gsem (y1 y2 <- L), cov(e.y1*e.y2)",
      'display "RC_COVLAT=" _rc',
      # 8. [fw=w] reports sum of frequency weights in e(N)
      "summarize fw",
      'display "FW_SUM=" %12.0f r(sum)',
      "gsem (yg <- x) [fw=fw]",
      'display "FW_EN=" %12.0f e(N)',
      # 9. Full .ster round-trip for both sem and gsem
      "sem (y2 <- y1 x)",
      "estimates save sem_full_rt.ster, replace",
      "estimates clear",
      "estimates use sem_full_rt.ster",
      "estat gof",
      'display "SSTER_CHI=" %12.4f r(chi2_ms)',
      "predict ster_xb, xb(y2)",
      "summarize ster_xb",
      'display "SSTER_PN=" r(N)',
      'use "v2_reg.dta", clear',
      "gsem (ycat <- x), mlogit",
      "estimates save gsem_full_rt.ster, replace",
      "estimates clear",
      "estimates use gsem_full_rt.ster",
      "estat eform",
      "predict gster_p1 gster_p2 gster_p3, pr",
      "generate gster_sum = gster_p1 + gster_p2 + gster_p3",
      "summarize gster_sum",
      'display "GSTER_PSUM=" %12.6f r(mean)',
      # 10. ssd renamed group variable + ssd repair
      'use "v2_reg.dta", clear',
      "ssd build y1 y2 y3, clear group(g)",
      "rename g g_renamed",
      "ssd repair",
      "ssd describe",
      'display "SSD_GR_OK=" r(G)'
    ),
    list(v2_reg = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  # 1. CFA estat ginvariant real LM score test
  expect_true(manual_num(res, "CFA_SP_R") >= 2, info = res$output)
  expect_true(is.finite(manual_num(res, "CFA_SP_MAX")) && manual_num(res, "CFA_SP_MAX") > 1.0, info = res$output)
  expect_true(is.finite(manual_num(res, "CFA_SP_P1")) && manual_num(res, "CFA_SP_P1") >= 0 && manual_num(res, "CFA_SP_P1") <= 1)
  # 2. mlogit predict & margins
  expect_manual_num_approx(res, "MP_SUM", 1.0, tol = 1e-5)
  expect_true(manual_num(res, "MP2_M") > 0.05 && manual_num(res, "MP2_M") < 0.95)
  expect_true(manual_num(res, "MP3_M") > 0.05 && manual_num(res, "MP3_M") < 0.95)
  expect_manual_num_approx(res, "MP2_DIFF", 0.0, tol = 1e-6)
  expect_manual_num_approx(res, "MM2_V", manual_num(res, "MP2_M"), tol = 1e-4)
  expect_manual_num_approx(res, "MM3_V", manual_num(res, "MP3_M"), tol = 1e-4)
  # 3. factor dydx
  expect_true(is.finite(manual_num(res, "DYDX_G1")) && abs(manual_num(res, "DYDX_G1")) > 0.1, info = res$output)
  # 4. lclass default marginal predict differs from class(1)
  expect_true(abs(manual_num(res, "PLCA_M") - manual_num(res, "PLCA_C1")) > 0.05, info = res$output)
  # 5. estat lcgof class_rhs r(321)
  expect_manual_num_approx(res, "RC_LCGOF_CRHS", 321, tol = 0)
  # 6. 1-vs-2 class lcstats Imhof p_vlmr/p_lmr
  lcs12 <- manual_section(res, "LCS12_START", "LCS12_END")
  c2_line <- grep("^\\s*2\\s+", lcs12$lines, value = TRUE)
  expect_true(length(c2_line) >= 1L, info = lcs12$output)
  c2_nums <- as.numeric(regmatches(c2_line[1], gregexpr("-?[0-9]+\\.?[0-9]*", c2_line[1]))[[1]])
  expect_true(length(c2_nums) >= 5L && is.finite(c2_nums[4]) && c2_nums[4] >= 0 && c2_nums[4] <= 1,
              info = paste("c2 line:", c2_line[1]))
  expect_true(is.finite(c2_nums[5]) && c2_nums[5] >= 0 && c2_nums[5] <= 1,
              info = paste("c2 line:", c2_line[1]))
  # 7. cov(e.y1*e.y2) with latent -> r(198)
  expect_manual_num_approx(res, "RC_COVLAT", 198, tol = 0)
  # 8. fweight e(N) == sum of weights
  expect_manual_num_approx(res, "FW_EN", manual_num(res, "FW_SUM"), tol = 0)
  # 9. Full .ster round-trip
  expect_true(is.finite(manual_num(res, "SSTER_CHI")))
  expect_manual_num_approx(res, "SSTER_PN", n, tol = 0)
  expect_manual_num_approx(res, "GSTER_PSUM", 1.0, tol = 1e-5)
  # 10. ssd renamed group var
  expect_manual_num_approx(res, "SSD_GR_OK", 2, tol = 0)
})

test_that("v3 review regressions: 3-level robust VCE, single-latent compound level, wildcard pr/mu, depvar dedup, multi-dydx, grp+factor dydx, byparm factor slopes, fweight propagation", {
  set.seed(555)
  n <- 180L
  g3 <- rep(1:6, each = 30L)
  g2 <- rep(1:3, length.out = n)
  u3 <- rnorm(6, sd = 0.6)[g3]
  u2_id <- interaction(g3, g2, drop = TRUE)
  u2 <- rnorm(nlevels(u2_id), sd = 0.5)[as.integer(u2_id)]
  x <- rnorm(n)
  g1 <- rbinom(n, 1L, 0.5)
  g2f <- rbinom(n, 1L, 0.5)
  grp <- rep(1:2, each = n / 2L)
  lp2 <- -0.3 + 0.8 * x
  lp3 <- 0.2 - 0.7 * x
  denom <- 1 + exp(lp2) + exp(lp3)
  probs <- cbind(1 / denom, exp(lp2) / denom, exp(lp3) / denom)
  ycat <- vapply(seq_len(n), function(i) sample(1:3, 1L, prob = probs[i, ]), integer(1))
  yord <- as.integer(cut(0.5 * x + rnorm(n), breaks = c(-Inf, -0.5, 0.5, Inf)))
  df <- data.frame(
    g3 = g3, g2 = g2, x = x, g1 = g1, g2f = g2f, grp = grp,
    fw = sample(1:3, n, replace = TRUE),
    ycat = ycat,
    yord = yord,
    y3 = 0.5 + 0.7 * x + u3 + u2 + rnorm(n, sd = 0.7),
    yg = 0.3 + 0.8 * g1 - 0.5 * g2f + 0.4 * grp + rnorm(n, sd = 0.7),
    ys1 = 0.4 + 0.6 * x + rnorm(n, sd = 0.6)
  )
  df$ys2 <- 0.2 + 0.9 * df$ys1 - 0.4 * df$x + rnorm(n, sd = 0.6)

  res <- run_synth_example(
    c(
      'use "v3_reg.dta", clear',
      # 1. 3-level gsem vce(robust) must NOT collapse to 0
      "gsem (y3 <- x M1[g3] M2[g3>g2])",
      'display "L3_OIM_SE=" %12.8f _se[y3:x]',
      "gsem (y3 <- x M1[g3] M2[g3>g2]), vce(robust)",
      'display "L3_ROB_SE=" %12.8f _se[y3:x]',
      # Single-latent compound nesting M1[g3>g2] must NOT panic
      "gsem (y3 <- x M1[g3>g2])",
      'display "L1C_LL=" %12.4f e(ll)',
      # 2. Wildcard predict on ologit and mlogit + default mu + e(depvar)/e(k_dv)/e(k_eq)
      "gsem (yord <- x), ologit",
      "predict ow*, pr",
      "generate owsum = ow1 + ow2 + ow3",
      "summarize owsum",
      'display "OW_SUM=" %12.6f r(mean)',
      "gsem (ycat <- x), mlogit",
      'display "ML_DEP=" e(depvar)',
      'display "ML_KDV=" e(k_dv)',
      'display "ML_KEQ=" e(k_eq)',
      "predict mw*, pr",
      "generate mwsum = mw1 + mw2 + mw3",
      "summarize mwsum",
      'display "MW_SUM=" %12.6f r(mean)',
      "predict mmu*",
      "generate mmusum = mmu1 + mmu2 + mmu3",
      "summarize mmusum",
      'display "MMU_SUM=" %12.6f r(mean)',
      "generate mmudiff = abs(mmu1 - mmu2)",
      "summarize mmudiff",
      'display "MMU_DIFF=" %12.6f r(mean)',
      # 3. Multi-variable dydx(ys1 x) on sem and margins grp, dydx(g1) on gsem
      "sem (ys2 <- ys1 x)",
      'display "SB1=" %12.6f _b[ys2:ys1]',
      'display "SB2=" %12.6f _b[ys2:x]',
      "margins, dydx(ys1 x)",
      "matrix SM = r(b)",
      'display "SMD1=" %12.6f el(SM, 1, 1)',
      'display "SMD2=" %12.6f el(SM, 1, 2)',
      "gsem (yg <- i.grp i.g1)",
      "margins grp, dydx(g1)",
      "matrix GM = r(b)",
      'display "GM_C=" colsof(GM)',
      'display "GM1=" %12.6f el(GM, 1, 1)',
      'display "GM2=" %12.6f el(GM, 1, 2)',
      # 4. byparm keeps distinct factor predictors separate
      'display "BYPF_START"',
      "gsem (yg <- i.g1 i.g2f), group(grp) byparm",
      'display "BYPF_END"',
      # 5. fweight propagates to e(N), e(nobs), estat ic
      "summarize fw",
      'display "FW_TOT=" %12.0f r(sum)',
      "gsem (yg <- x) [fw=fw]",
      'display "FW_EN2=" %12.0f e(N)',
      "matrix FNOBS = e(nobs)",
      'display "FW_NOBS=" %12.0f el(FNOBS, 1, 1)',
      "estat ic",
      'display "FW_ICN=" %12.0f r(N)',
      # 6. margins dydx()/at() validation r(111) and [fw=fw] vce(robust) == expand fw
      "sem (ys2 <- ys1 x)",
      "capture margins, dydx(no_such_var)",
      'display "RC_SM_DY=" _rc',
      "capture margins, at(no_such_var=1)",
      'display "RC_SM_AT=" _rc',
      "gsem (yg <- x) [fw=fw], vce(robust)",
      'display "FW_ROB_SE=" %12.8f _se[yg:x]',
      "capture margins, dydx(no_such_var)",
      'display "RC_GM_DY=" _rc',
      "capture margins, at(no_such_var=1)",
      'display "RC_GM_AT=" _rc',
      "expand fw",
      "gsem (yg <- x), vce(robust)",
      'display "EXP_ROB_SE=" %12.8f _se[yg:x]',
      # 7. Final audit regressions (50_2.diff)
      'use "v3_reg.dta", clear',
      "capture gsem (g1 <- x M1[g3] M2[g2]), logit",
      'display "RC_CROSSED_LOGIT=" _rc',
      "gsem (y3 <- x M2[g3>g2] M1[g3])",
      'display "L3_REV_LL=" %12.4f e(ll)',
      "gsem (y3 <- x M1[g3] M2[g3>g2])",
      'display "L3_FWD_LL=" %12.4f e(ll)',
      "capture gsem (1: y3 <- x) (2: y3 <- x), lclass(C 2)",
      'display "RC_GSEM_SEL=" _rc',
      "capture gsem (1: i.ycat <- x), mlogit",
      'display "RC_GSEM_MSEL=" _rc',
      "fmm 2: regress yg x",
      "capture lcstats .",
      'display "RC_LCSTATS_FMM=" _rc',
      "sem (ys2 <- ys1 x)",
      "regress ys2 ys1 x",
      "capture sem",
      'display "RC_SEM_REPLAY=" _rc',
      "gsem (yg <- x)",
      "regress yg x",
      "capture gsem",
      'display "RC_GSEM_REPLAY=" _rc',
      "capture lcstats .",
      'display "RC_LCSTATS_STALE=" _rc',
      "gsem (ycat <- x), mlogit",
      "estat eform, level(90)",
      "estat eform 2.ycat, level(90)",
      "sem (ys2 <- ys1@b x@b)",
      "estat eqtest",
      "matrix EQT = r(eqtest)",
      'display "EQT_CHI=" %12.4f el(EQT, 1, 1)',
      'display "EQT_DF=" el(EQT, 1, 2)',
      "gsem (yg <- x)",
      "capture margins no_such_var",
      'display "RC_GM_POS=" _rc',
      "gsem (ycat <- ), mlogit lclass(C 2)",
      "estat lcmean",
      "matrix MLCM = r(b)",
      'display "MLCM_C=" colsof(MLCM)',
      "capture gsem (yg <- x, badopt)",
      'display "RC_EQOPT=" _rc',
      "constraint define 1 _b[yg:x] = 0",
      "constraint define 2 _b[yg:_cons] = 0",
      "capture gsem (yg <- x), constraints(1/2)",
      'display "RC_CNUMLIST=" _rc',
      "capture gsem (yg <- x), constraints(foo)",
      'display "RC_CBAD=" _rc',
      "generate w_neg = -1",
      "capture sem (ys2 <- ys1) [pw=w_neg]",
      'display "RC_SEM_NEGW=" _rc',
      "generate w_frac = 1.5",
      "capture sem (ys2 <- ys1) [fw=w_frac]",
      'display "RC_SEM_FRACFW=" _rc',
      "ssd build ys1 ys2 x, clear",
      "sem (ys2 <- ys1 x)",
      "capture predict s_bad, xb(ys2)",
      'display "RC_SSD_PRED=" _rc',
      "capture margins, dydx(x)",
      'display "RC_SSD_MARG=" _rc',
      'use "v3_reg.dta", clear',
      "ssd build y3-ys2, clear",
      "ssd describe",
      'display "SSD_RNG_V=" r(v1)'
    ),
    list(v3_reg = df)
  )

  expect_identical(res$status, 0L, info = res$output)
  # 1. 3-level robust VCE & single-latent compound nesting
  l3_oim <- manual_num(res, "L3_OIM_SE")
  l3_rob <- manual_num(res, "L3_ROB_SE")
  expect_true(is.finite(l3_rob) && l3_rob > 1e-3 && abs(l3_rob - l3_oim) > 1e-5, info = res$output)
  expect_true(is.finite(manual_num(res, "L1C_LL")))
  # 2. Wildcard predict & default mu & e(depvar)/e(k_dv)/e(k_eq)
  expect_manual_num_approx(res, "OW_SUM", 1.0, tol = 1e-5)
  expect_identical(manual_tag(res, "ML_DEP"), "ycat")
  expect_manual_num_approx(res, "ML_KDV", 1, tol = 0)
  expect_manual_num_approx(res, "ML_KEQ", 2, tol = 0)
  expect_manual_num_approx(res, "MW_SUM", 1.0, tol = 1e-5)
  expect_manual_num_approx(res, "MMU_SUM", 1.0, tol = 1e-5)
  expect_true(manual_num(res, "MMU_DIFF") > 0.01, info = res$output)
  # 3. Multi-variable dydx & grp + factor dydx
  expect_manual_num_approx(res, "SMD1", manual_num(res, "SB1"), tol = 1e-4)
  expect_manual_num_approx(res, "SMD2", manual_num(res, "SB2"), tol = 1e-4)
  expect_manual_num_approx(res, "GM_C", 2, tol = 0)
  expect_true(is.finite(manual_num(res, "GM1")) && abs(manual_num(res, "GM1")) > 0.1, info = res$output)
  expect_true(is.finite(manual_num(res, "GM2")) && abs(manual_num(res, "GM2")) > 0.1, info = res$output)
  # 4. byparm distinct factor slopes
  bypf <- manual_section(res, "BYPF_START", "BYPF_END")
  g1_idx <- grep("#(?:c\\.)?1\\.g1\\b", bypf$lines)
  g2_idx <- grep("#(?:c\\.)?1\\.g2f\\b", bypf$lines)
  expect_true(length(g1_idx) == 2L && length(g2_idx) == 2L &&
                (max(g1_idx) < min(g2_idx) || max(g2_idx) < min(g1_idx)),
              info = bypf$output)
  # 5. fweight propagation
  fw_tot <- manual_num(res, "FW_TOT")
  expect_manual_num_approx(res, "FW_EN2", fw_tot, tol = 0)
  expect_manual_num_approx(res, "FW_NOBS", fw_tot, tol = 0)
  expect_manual_num_approx(res, "FW_ICN", fw_tot, tol = 0)
  # 6. margins r(111) validation & fweight vce(robust) == expand fw
  expect_manual_num_approx(res, "RC_SM_DY", 111, tol = 0)
  expect_manual_num_approx(res, "RC_SM_AT", 111, tol = 0)
  expect_manual_num_approx(res, "RC_GM_DY", 111, tol = 0)
  expect_manual_num_approx(res, "RC_GM_AT", 111, tol = 0)
  expect_manual_num_approx(res, "FW_ROB_SE", manual_num(res, "EXP_ROB_SE"), tol = 1e-5)
  # 7. Final audit regressions (50_2.diff)
  expect_manual_num_approx(res, "RC_CROSSED_LOGIT", 198, tol = 0)
  expect_manual_num_approx(res, "L3_REV_LL", manual_num(res, "L3_FWD_LL"), tol = 1e-2)
  expect_manual_num_approx(res, "RC_GSEM_SEL", 198, tol = 0)
  expect_manual_num_approx(res, "RC_GSEM_MSEL", 198, tol = 0)
  expect_manual_num_approx(res, "RC_LCSTATS_FMM", 0, tol = 0)
  expect_manual_num_approx(res, "RC_SEM_REPLAY", 301, tol = 0)
  expect_manual_num_approx(res, "RC_GSEM_REPLAY", 301, tol = 0)
  expect_manual_num_approx(res, "RC_LCSTATS_STALE", 301, tol = 0)
  expect_true(is.finite(manual_num(res, "EQT_CHI")) && manual_num(res, "EQT_CHI") > 0, info = res$output)
  expect_manual_num_approx(res, "EQT_DF", 1, tol = 0)
  expect_manual_num_approx(res, "RC_GM_POS", 111, tol = 0)
  expect_manual_num_approx(res, "MLCM_C", 4, tol = 0)
  expect_manual_num_approx(res, "RC_EQOPT", 198, tol = 0)
  expect_manual_num_approx(res, "RC_CNUMLIST", 0, tol = 0)
  expect_manual_num_approx(res, "RC_CBAD", 198, tol = 0)
  expect_manual_num_approx(res, "RC_SEM_NEGW", 402, tol = 0)
  expect_manual_num_approx(res, "RC_SEM_FRACFW", 401, tol = 0)
  expect_manual_num_approx(res, "RC_SSD_PRED", 459, tol = 0)
  expect_manual_num_approx(res, "RC_SSD_MARG", 459, tol = 0)
  expect_identical(manual_tag(res, "SSD_RNG_V"), "y3")
})
