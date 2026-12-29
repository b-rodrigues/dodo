# Regression suite covering every mathematical, statistical, parser,
# persistence, validation, and graphics fix from the [FMM] code review.

test_that("FMM review fixes 1A-1E: scores, constraints, margins, small-scale SEs, aux lookup", {
  set.seed(20261)
  n <- 240L
  x1 <- rnorm(n, mean = 10, sd = 1.0)
  x2 <- rnorm(n)
  z1 <- rnorm(n)
  cls <- ifelse(runif(n) < fmm_invlogit(0.1 + 1.0 * z1), 2L, 1L)
  y <- ifelse(cls == 1L, 2.0 + 0.4 * x1 - 0.3 * x2 + rnorm(n, 0, 0.6),
              2.0 + 1.2 * x1 + 0.5 * x2 + rnorm(n, 0, 0.9))
  # Pointmass + Poisson data
  cls_pm <- ifelse(runif(n) < 0.35, 1L, 2L)
  y_pm <- ifelse(cls_pm == 1L, 0L, rpois(n, exp(0.8 + 0.3 * x2)))
  # Polynomial + lcprob covariate data
  age <- rnorm(n, mean = 40, sd = 8)
  cls_nl <- ifelse(runif(n) < fmm_invlogit(-2.0 + 0.05 * age), 2L, 1L)
  y_nl <- ifelse(cls_nl == 1L, 1.0 + 0.1 * age - 0.001 * age^2 + rnorm(n, 0, 0.5),
                 5.0 + 0.2 * age - 0.002 * age^2 + rnorm(n, 0, 0.6))
  # IV data
  z_iv <- rnorm(n)
  u_iv <- rnorm(n)
  y2_iv <- 0.5 + 0.8 * z_iv + 0.5 * x2 + 0.6 * u_iv + rnorm(n, 0, 0.4)
  y_iv <- ifelse(cls == 1L, 1.0 + 0.7 * y2_iv + 0.5 * x2 + 0.5 * u_iv + rnorm(n, 0, 0.4),
                 4.0 + 1.4 * y2_iv - 0.4 * x2 + 0.5 * u_iv + rnorm(n, 0, 0.5))

  df <- data.frame(y = y, x1 = x1, x2 = x2, z1 = z1, y_pm = y_pm,
                   age = age, y_nl = y_nl, z_iv = z_iv, y2_iv = y2_iv, y_iv = y_iv)

  res <- run_manual_example(
    c(
      'use "rev1.dta", clear',
      # 1A: predict, scores sums to e(gradient)
      "fmm 2, lcprob(z1) nolog: regress y x1 x2",
      "predict sc*, scores",
      "matrix grad = e(gradient)",
      "summarize sc2, meanonly",
      'display "SC2_SUM=" %16.12g r(sum)',
      'display "GR2=" %16.12g el(grad,1,2)',
      "summarize sc5, meanonly",
      'display "SC5_SUM=" %16.12g r(sum)',
      'display "GR5=" %16.12g el(grad,1,5)',
      # 1E: aux parameter lookup with bracket, colon, and hash legend
      'display "AUX_COLON=" %16.12g _b[/var(e.y):1.Class]',
      'display "AUX_HASH=" %16.12g _b[/var(e.y)#1.Class]',
      "test [/var(e.y)]1.Class = [/var(e.y)]2.Class",
      'display "AUX_TEST_P=" %16.12g r(p)',
      # 1B: lcinvariant(cons) with mean(x1)=10
      "fmm 2, lcinvariant(cons) nolog: regress y x1 x2",
      'display "CONS_C1=" %16.12g _b[y:1.Class]',
      'display "CONS_C2=" %16.12g _b[y:2.Class]',
      # 1B: posted _cons constraint, aux var constraint, and hash legend constraint
      "constraint define 1 [y]1.Class = 5",
      "constraint define 2 _b[/var(e.y)#1.Class] = 1.5",
      "fmm 2, constraints(1 2) nocnsreport nolog: regress y x1 x2",
      'display "CNS_B_CONS1=" %16.12g _b[y:1.Class]',
      'display "CNS_B_VAR1=" %16.12g _b[/var(e.y):1.Class]',
      "constraint define 3 [/var(e.y)]1.Class = [/var(e.y)]2.Class",
      "fmm 2, constraints(3) nocnsreport nolog: regress y x1 x2",
      'display "CNS_VEQ_DIFF=" %16.12g abs(_b[/var(e.y):1.Class] - _b[/var(e.y):2.Class])',
      "capture noisily fmm 2, constraints(999) nolog: regress y x1 x2",
      'display "ERR_MISS_CNS=" _rc',
      "constraint define 4 [y]1.Class#c.bogus = 1",
      "capture noisily fmm 2, constraints(4) nolog: regress y x1 x2",
      'display "ERR_BAD_CNS=" _rc',
      "constraint define 5 _b[/var(e.y)#1.Class] + _b[/var(e.y)#2.Class] = 2",
      "capture noisily fmm 2, constraints(5) nolog: regress y x1 x2",
      'display "ERR_NL_CNS=" _rc',
      # 1C: margins with lcprob(age) and c.age##c.age
      "fmm 2, lcprob(age) nolog: regress y_nl c.age##c.age",
      "margins, predict(mu) at(age=(30 50))",
      'display "MG_NL_1=" %16.12g el(r(b),1,1)',
      'display "MG_NL_2=" %16.12g el(r(b),1,2)',
      'display "MG_NL_SE1=" %16.12g sqrt(el(r(V),1,1))',
      "margins, dydx(age) predict(mu)",
      'display "MG_DYDX_AGE=" %16.12g el(r(b),1,1)',
      # 1C: margins on (pointmass) + (poisson) must return mixture mean, not E[Y|C=2]
      "fmm, nolog: (pointmass y_pm) (poisson y_pm x2)",
      "margins, predict(mu)",
      'display "PM_MG_MU=" %16.12g el(r(b),1,1)',
      "margins, predict(mu class(2))",
      'display "PM_C2_MU=" %16.12g el(r(b),1,1)',
      "predict pm_p1, classpr class(1)",
      "predict pm_m2, mu class(2)",
      "gen pm_exp = (1 - pm_p1) * pm_m2",
      "summarize pm_exp, meanonly",
      'display "PM_EXP_MEAN=" %16.12g r(mean)',
      # 1C + 2.5: ivregress trailing exogenous regressor + margins at(z_iv=0)
      "fmm 2, nolog: ivregress y_iv (y2_iv = z_iv) x2",
      'display "IV_HAS_X2=" %16.12g _b[y_iv:2.Class#c.x2]',
      "margins, at(z_iv=0) predict(mu)",
      'display "IV_MG_OK=" %16.12g el(r(b),1,1)'
    ),
    dta_files = list("rev1.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # 1A
  expect_true(abs(manual_num(res, "SC2_SUM") - manual_num(res, "GR2")) < 1e-4)
  expect_true(abs(manual_num(res, "SC5_SUM") - manual_num(res, "GR5")) < 1e-4)
  # 1E
  expect_true(is.finite(manual_num(res, "AUX_COLON")))
  expect_equal(manual_num(res, "AUX_COLON"), manual_num(res, "AUX_HASH"), tolerance = 1e-12)
  expect_true(is.finite(manual_num(res, "AUX_TEST_P")))
  # 1B
  expect_equal(manual_num(res, "CONS_C1"), manual_num(res, "CONS_C2"), tolerance = 1e-7)
  expect_equal(manual_num(res, "CNS_B_CONS1"), 5.0, tolerance = 1e-7)
  expect_equal(manual_num(res, "CNS_B_VAR1"), 1.5, tolerance = 1e-7)
  expect_true(manual_num(res, "CNS_VEQ_DIFF") < 1e-7)
  expect_equal(manual_num(res, "ERR_MISS_CNS"), 111)
  expect_equal(manual_num(res, "ERR_BAD_CNS"), 198)
  expect_equal(manual_num(res, "ERR_NL_CNS"), 198)
  # 1C
  expect_true(is.finite(manual_num(res, "MG_NL_1")))
  expect_true(manual_num(res, "MG_NL_2") > manual_num(res, "MG_NL_1"))
  expect_true(manual_num(res, "MG_NL_SE1") > 0)
  expect_true(is.finite(manual_num(res, "MG_DYDX_AGE")) && manual_num(res, "MG_DYDX_AGE") > 0)
  expect_equal(manual_num(res, "PM_MG_MU"), manual_num(res, "PM_EXP_MEAN"), tolerance = 1e-5)
  expect_true(manual_num(res, "PM_MG_MU") < manual_num(res, "PM_C2_MU") - 0.1)
  # IV trailing exog + margins
  expect_true(is.finite(manual_num(res, "IV_HAS_X2")))
  expect_true(is.finite(manual_num(res, "IV_MG_OK")))
})

test_that("FMM review fixes 1D, 2, 3, 4: small-scale SEs, fweight, lcstats, CDF, post, ster, validation, histogram", {
  set.seed(20262)
  n <- 120L
  x <- rnorm(n)
  y <- ifelse(seq_len(n) <= n / 2L, -2.0 + 0.5 * x, 2.0 + 0.8 * x) + rnorm(n, 0, 0.5)
  fw <- sample(1:3, n, replace = TRUE)
  y_bin <- rbinom(n, 6L, fmm_invlogit(0.2 + 0.5 * x))
  y_nb <- rnbinom(n, mu = exp(0.6 + 0.3 * x), size = 2.0)
  y_ord <- sample(1:3, n, replace = TRUE, prob = c(0.3, 0.4, 0.3))
  y_beta <- pmin(pmax(rbeta(n, 2, 3), 0.01), 0.99)
  y_beta_bad <- y_beta
  y_beta_bad[5] <- 0.0
  y_tp <- rpois(n, exp(1.0 + 0.2 * x)) + 1L
  y_tp_bad <- y_tp
  y_tp_bad[3] <- 0L
  y_tr <- rnorm(n, 2.0, 1.0)
  y_tr[1] <- -5.0 # outside ll(0)
  w_neg <- rep(1.0, n)
  w_neg[2] <- -1.0
  w_frac <- rep(1.5, n)

  df <- data.frame(y = y, x = x, fw = fw, y_bin = y_bin, y_nb = y_nb, y_ord = y_ord,
                   y_beta = y_beta, y_beta_bad = y_beta_bad,
                   y_tp = y_tp, y_tp_bad = y_tp_bad, y_tr = y_tr,
                   w_neg = w_neg, w_frac = w_frac)
  df_exp <- df[rep(seq_len(n), fw), c("y", "x")]

  # 1D: stamp.dta robust / opg delta-method SEs positive
  res_stamp <- run_manual_example(
    c(
      'use "stamp.dta", clear',
      "quietly fmm 3, vce(robust) nolog: regress thickness",
      "estat lcmean",
      'display "ST_ROB_SE1=" %16.12g sqrt(el(r(V),1,1))',
      'display "ST_ROB_SE2=" %16.12g sqrt(el(r(V),1,2) * 0 + el(r(V),2,2))',
      "quietly fmm 3, vce(opg) nolog: regress thickness",
      "estat lcprob",
      'display "ST_OPG_SE1=" %16.12g sqrt(el(r(V),1,1))'
    ),
    data = "stamp"
  )
  on.exit(unlink(res_stamp$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_stamp$status, 0L, info = res_stamp$output)
  expect_true(manual_num(res_stamp, "ST_ROB_SE1") > 0)
  expect_true(manual_num(res_stamp, "ST_ROB_SE2") > 0)
  expect_true(manual_num(res_stamp, "ST_OPG_SE1") > 0)

  res <- run_manual_example(
    c(
      'use "rev2.dta", clear',
      # 2.1: fweight robust matches expanded data
      "fmm 2 [fweight=fw], vce(robust) nolog: regress y x",
      'display "FW_SE=" %16.12g _se[y:1.Class]',
      # 2.2: lcstats all ignores non-fmm estimates & preserves store order
      "regress y x",
      "estimates store ols_m",
      "quietly fmm 2, nolog: regress y x",
      "estimates store m_two",
      "quietly fmm 1, nolog: regress y x",
      "estimates store m_one",
      "lcstats all",
      'display "LCS_ROWS=" %16.12g rowsof(r(S))',
      'display "LCS_R1_C=" %16.12g el(r(S),1,1)',
      'display "LCS_R2_C=" %16.12g el(r(S),2,1)',
      # 2.2: lcstats omits VLMR when rank does not increase
      "quietly fmm 2, lcinvariant(all) nolog: regress y x",
      "estimates store m_two_c",
      "lcstats m_one m_two_c",
      'display "LCS_DF_M=" %16.12g el(r(S),2,10)',
      # 2.6: estimates save / estimates use preserves FmmResult
      'estimates save "rev2_fmm.ster", replace',
      "estimates clear",
      'estimates use "rev2_fmm.ster"',
      "fmm, noheader notable",
      'display "STER_LL=" %16.12g e(ll)',
      "estat lcmean, nose",
      'display "STER_LCM=" %16.12g el(r(b),1,1)',
      # 2.3: predict, distribution for glm binomial/nbinomial and ologit obs category
      "quietly fmm 2, nolog: glm y_bin x, family(binomial 6)",
      "predict c_bin, distribution class(1)",
      "predict d_bin, density class(1)",
      "gen bin_ok = (c_bin >= d_bin - 1e-9) & (c_bin <= 1 + 1e-9)",
      "summarize bin_ok, meanonly",
      'display "BIN_CDF_MIN=" %16.12g r(min)',
      "quietly fmm 2, nolog: glm y_nb x, family(nbinomial)",
      "predict c_nb, distribution class(1)",
      "predict d_nb, density class(1)",
      "gen nb_ok = (c_nb >= d_nb - 1e-9) & (c_nb <= 1 + 1e-9)",
      "summarize nb_ok, meanonly",
      'display "NB_CDF_MIN=" %16.12g r(min)',
      "quietly fmm 2, nolog: ologit y_ord x",
      "predict c_ol, distribution class(1)",
      "gen ol_hi = (y_ord == 3) & abs(c_ol - 1) > 1e-9",
      "summarize ol_hi, meanonly",
      'display "OL_HI_BAD=" %16.12g r(sum)',
      # 2.4: estat lcmean, post updates test / _b / clears last_fmm
      "quietly fmm 2, nolog: regress y x",
      "estat lcmean, post",
      'display "LCM_POST_B1=" %16.12g _b[1.Class]',
      "test 1.Class = 2.Class",
      'display "LCM_POST_TP=" %16.12g r(p)',
      "capture noisily estat lcmean",
      'display "LCM_AFTER_POST_RC=" _rc',
      # 3.1: validation errors
      "capture noisily fmm 2, nolog: betareg y_beta_bad x",
      'display "ERR_BETA=" _rc',
      "capture noisily fmm 2, nolog: glm y_beta_bad x, family(beta)",
      'display "ERR_GLM_BETA=" _rc',
      "capture noisily fmm 2, nolog: tpoisson y_tp_bad x, ll(0)",
      'display "ERR_TPOIS=" _rc',
      # Hybrid (pointmass) (tpoisson) must still accept y == 0
      "fmm, nolog: (pointmass y_tp_bad) (tpoisson y_tp_bad x, ll(0))",
      'display "HYB_PMTP_LL=" %16.12g e(ll)',
      # truncreg excludes y <= ll(0)
      "quietly fmm 2, nolog: truncreg y_tr x, ll(0)",
      'display "TR_N=" %16.12g e(N)',
      # weight errors
      "capture noisily fmm 2 [fweight=w_neg], nolog: regress y x",
      'display "ERR_WNEG=" _rc',
      "capture noisily fmm 2 [fweight=w_frac], nolog: regress y x",
      'display "ERR_WFRAC=" _rc',
      # nonconvergence message
      'display "NC_BEGIN"',
      "fmm 2, iterate(1) emopts(iterate(0)) nolog: regress y x",
      'display "NC_END"',
      'display "NC_RC=" %16.12g e(rc)',
      # 4.3: twoway histogram opacity + frequency
      'twoway (histogram y, fcolor(%50) frequency), name(h_rev, replace)',
      'graph export "h_rev.svg", replace',
      # Expanded dataset check for fweight robust
      'use "rev2_exp.dta", clear',
      "fmm 2, vce(robust) nolog: regress y x",
      'display "EXP_SE=" %16.12g _se[y:1.Class]'
    ),
    dta_files = list("rev2.dta" = df, "rev2_exp.dta" = df_exp)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # 2.1
  expect_equal(manual_num(res, "FW_SE"), manual_num(res, "EXP_SE"), tolerance = 1e-4)
  # 2.2
  expect_equal(manual_num(res, "LCS_ROWS"), 2)
  expect_equal(manual_num(res, "LCS_R1_C"), 2) # store order: m_two before m_one
  expect_equal(manual_num(res, "LCS_R2_C"), 1)
  expect_true(is.na(manual_num(res, "LCS_DF_M")))
  # 2.6
  expect_true(is.finite(manual_num(res, "STER_LL")))
  expect_true(is.finite(manual_num(res, "STER_LCM")))
  # 2.3
  expect_equal(manual_num(res, "BIN_CDF_MIN"), 1)
  expect_equal(manual_num(res, "NB_CDF_MIN"), 1)
  expect_equal(manual_num(res, "OL_HI_BAD"), 0)
  # 2.4
  expect_true(is.finite(manual_num(res, "LCM_POST_B1")))
  expect_true(is.finite(manual_num(res, "LCM_POST_TP")))
  expect_equal(manual_num(res, "LCM_AFTER_POST_RC"), 321)
  # 3.1
  expect_equal(manual_num(res, "ERR_BETA"), 459)
  expect_equal(manual_num(res, "ERR_GLM_BETA"), 459)
  expect_equal(manual_num(res, "ERR_TPOIS"), 459)
  expect_true(is.finite(manual_num(res, "HYB_PMTP_LL")))
  expect_true(sum(y_tr <= 0) >= 1)
  expect_equal(manual_num(res, "TR_N"), sum(y_tr > 0))
  expect_equal(manual_num(res, "ERR_WNEG"), 402)
  expect_equal(manual_num(res, "ERR_WFRAC"), 401)
  nc <- manual_section(res, "NC_BEGIN", "NC_END")
  expect_true(any(grepl("convergence not achieved", nc$lines)))
  expect_equal(manual_num(res, "NC_RC"), 430)
  # 4.3
  svg_path <- file.path(res$workdir, "h_rev.svg")
  expect_true(file.exists(svg_path))
  svg_txt <- paste(readLines(svg_path, warn = FALSE), collapse = "\n")
  expect_true(grepl('fill-opacity="0.50"', svg_txt, fixed = TRUE))
})

test_that("Pass-2 fixes: hybrid zero-inflated beta, unconstrained scores under lcinvariant, margins hardening, ster column shift", {
  set.seed(20263)
  n <- 180L
  unused <- rnorm(n)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  sex <- rbinom(n, 1L, 0.5)
  cls <- ifelse(runif(n) < 0.5, 1L, 2L)
  y <- ifelse(cls == 1L, -2.5 + 0.3 * x1 + 0.4 * x2 + 0.6 * sex + rnorm(n, 0, 0.5),
              2.5 + 1.8 * x1 - 0.5 * x2 - 0.3 * sex + rnorm(n, 0, 0.6))
  y_zib <- ifelse(runif(n) < 0.25, 0.0, pmin(pmax(rbeta(n, 2, 3), 0.01), 0.99))
  y_zib_bad <- y_zib
  y_zib_bad[5] <- 1.0
  df <- data.frame(unused = unused, y = y, x1 = x1, x2 = x2, sex = sex,
                   y_zib = y_zib, y_zib_bad = y_zib_bad)

  res <- run_manual_example(
    c(
      'use "p2.dta", clear',
      # 2A + 3: hybrid zero-inflated beta succeeds; uncovered y==1 still fails r(459)
      "fmm, nolog: (pointmass y_zib, value(0)) (betareg y_zib x1)",
      'display "ZIB_LL=" %16.12g e(ll)',
      "capture noisily fmm, nolog: (pointmass y_zib_bad, value(0)) (betareg y_zib_bad x1)",
      'display "ZIB_BAD_RC=" _rc',
      # 2B: unconstrained per-equation scores & gradient under lcinvariant(coef)
      "fmm 2, lcinvariant(coef) nolog: regress y x1 x2",
      "predict sc*, scores",
      "matrix g = e(gradient)",
      "summarize sc2, meanonly",
      'display "SC2_SUM=" %16.12g r(sum)',
      "summarize sc6, meanonly",
      'display "SC6_SUM=" %16.12g r(sum)',
      'display "G2=" %16.12g el(g,1,2)',
      'display "G6=" %16.12g el(g,1,6)',
      "gen sc_diff = abs(sc2 - sc6)",
      "summarize sc_diff, meanonly",
      'display "SC_MAX_DIFF=" %16.12g r(max)',
      # 2D: margins hardening (marginlist, if, multi-var dydx, multi-binding at, bad opt)
      "fmm 2, nolog: regress y x1 x2 i.sex",
      "margins sex, predict(mu)",
      'display "ML_S0=" %16.12g el(r(b),1,1)',
      'display "ML_S1=" %16.12g el(r(b),1,2)',
      "margins, at(sex=(0 1)) predict(mu)",
      'display "AT_S0=" %16.12g el(r(b),1,1)',
      'display "AT_S1=" %16.12g el(r(b),1,2)',
      "margins if sex == 1, predict(mu)",
      'display "IF_N=" %16.12g r(N)',
      'display "IF_B=" %16.12g el(r(b),1,1)',
      "margins, predict(mu)",
      'display "ALL_B=" %16.12g el(r(b),1,1)',
      "margins, dydx(x1 x2) predict(mu)",
      'display "DY_1=" %16.12g el(r(b),1,1)',
      'display "DY_2=" %16.12g el(r(b),1,2)',
      "margins, dydx(x1) predict(mu)",
      'display "DY_S1=" %16.12g el(r(b),1,1)',
      "margins, dydx(x2) predict(mu)",
      'display "DY_S2=" %16.12g el(r(b),1,1)',
      "margins, at(x1=0 x2=1) predict(mu)",
      'display "MAT_B=" %16.12g el(r(b),1,1)',
      "margins, at(x1=0) predict(mu)",
      'display "MAT_X1=" %16.12g el(r(b),1,1)',
      "capture noisily margins, bogusopt",
      'display "ERR_MG_OPT=" _rc',
      # 2E: .ster reload after dropping a leading column (shifts all column indices)
      "margins, at(x1=1) predict(mu)",
      'display "STER_PRE=" %16.12g el(r(b),1,1)',
      'estimates save "p2_m.ster", replace',
      "drop unused",
      "estimates clear",
      'estimates use "p2_m.ster"',
      "margins, at(x1=1) predict(mu)",
      'display "STER_POST=" %16.12g el(r(b),1,1)'
    ),
    dta_files = list("p2.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # 2A + 3
  expect_true(is.finite(manual_num(res, "ZIB_LL")))
  expect_equal(manual_num(res, "ZIB_BAD_RC"), 459)
  # 2B
  expect_equal(manual_num(res, "SC2_SUM"), manual_num(res, "G2"), tolerance = 1e-4)
  expect_equal(manual_num(res, "SC6_SUM"), manual_num(res, "G6"), tolerance = 1e-4)
  expect_true(abs(manual_num(res, "G2")) > 1.0)
  expect_true(abs(manual_num(res, "G2") + manual_num(res, "G6")) < 1e-3)
  expect_true(manual_num(res, "SC_MAX_DIFF") > 0.1)
  # 2D
  expect_equal(manual_num(res, "ML_S0"), manual_num(res, "AT_S0"), tolerance = 1e-7)
  expect_equal(manual_num(res, "ML_S1"), manual_num(res, "AT_S1"), tolerance = 1e-7)
  expect_true(abs(manual_num(res, "ML_S1") - manual_num(res, "ML_S0")) > 1e-3)
  expect_equal(manual_num(res, "IF_N"), sum(sex == 1L))
  expect_true(abs(manual_num(res, "IF_B") - manual_num(res, "ALL_B")) > 1e-3)
  expect_equal(manual_num(res, "DY_1"), manual_num(res, "DY_S1"), tolerance = 1e-7)
  expect_equal(manual_num(res, "DY_2"), manual_num(res, "DY_S2"), tolerance = 1e-7)
  expect_true(abs(manual_num(res, "DY_1")) > 0.1)
  expect_true(abs(manual_num(res, "MAT_B") - manual_num(res, "MAT_X1")) > 1e-3)
  expect_equal(manual_num(res, "ERR_MG_OPT"), 198)
  # 2E
  expect_equal(manual_num(res, "STER_PRE"), manual_num(res, "STER_POST"), tolerance = 1e-7)
})

test_that("Pass-3 fixes: svy subpop empty-PSU df/variance and margins marginlist+multi-dydx labels", {
  set.seed(20264)
  # 2 strata x 4 PSUs (8 PSUs total, df_r = 6); 4 PSUs have zero subpop obs
  n_per_psu <- 25L
  strata <- rep(c(1L, 2L), each = 4L * n_per_psu)
  psu <- rep(1:8, each = n_per_psu)
  sub <- ifelse(psu %in% c(1L, 2L, 5L, 6L), 1L, 0L)
  pw <- runif(length(psu), 1.0, 3.0)
  x1 <- rnorm(length(psu))
  x2 <- rnorm(length(psu))
  sex <- rbinom(length(psu), 1L, 0.5)
  cls <- ifelse(runif(length(psu)) < 0.5, 1L, 2L)
  y1 <- 1.2 + 0.9 * x1 + rnorm(length(psu), 0, 0.6)
  y1[sub == 0L] <- NA_real_  # out-of-subpop missing y must still keep PSU in design
  y2 <- ifelse(cls == 1L, -2.5 + 0.5 * x1 + 0.4 * x2 + 0.7 * sex + rnorm(length(psu), 0, 0.5),
               2.5 + 1.6 * x1 - 0.6 * x2 - 0.4 * sex + rnorm(length(psu), 0, 0.6))
  y2_sub <- y2
  y2_sub[sub == 0L] <- NA_real_
  df <- data.frame(strata = strata, psu = psu, sub = sub, pw = pw, x1 = x1, x2 = x2,
                   sex = sex, y1 = y1, y2 = y2, y2_sub = y2_sub)

  res <- run_manual_example(
    c(
      'use "p3.dta", clear',
      "svyset psu [pweight=pw], strata(strata)",
      # 1-class svy, subpop(): fmm vs svy, subpop(): regress
      "svy, subpop(sub): regress y1 x1",
      'display "REG_B1=" %16.12g _b[x1]',
      'display "REG_SE1=" %16.12g _se[x1]',
      'display "REG_BC=" %16.12g _b[_cons]',
      'display "REG_SEC=" %16.12g _se[_cons]',
      'display "REG_N=" %16.12g e(N)',
      'display "REG_NSUB=" %16.12g e(N_sub)',
      'display "REG_NSTR=" %16.12g e(N_strata)',
      'display "REG_NPSU=" %16.12g e(N_psu)',
      'display "REG_DFR=" %16.12g e(df_r)',
      "svy, subpop(sub): fmm 1, nolog: regress y1 x1",
      'display "FMM1_B1=" %16.12g _b[y1:1.Class#c.x1]',
      'display "FMM1_SE1=" %16.12g _se[y1:1.Class#c.x1]',
      'display "FMM1_BC=" %16.12g _b[y1:1.Class]',
      'display "FMM1_SEC=" %16.12g _se[y1:1.Class]',
      'display "FMM1_N=" %16.12g e(N)',
      'display "FMM1_NSUB=" %16.12g e(N_sub)',
      'display "FMM1_NSTR=" %16.12g e(N_strata)',
      'display "FMM1_NPSU=" %16.12g e(N_psu)',
      'display "FMM1_DFR=" %16.12g e(df_r)',
      # 2-class svy, subpop() vs if sub == 1 (empty PSUs retained vs dropped)
      "svy, subpop(sub): fmm 2, nolog: regress y2_sub x1",
      'display "FMM2_NSTR=" %16.12g e(N_strata)',
      'display "FMM2_NPSU=" %16.12g e(N_psu)',
      'display "FMM2_DFR=" %16.12g e(df_r)',
      'display "FMM2_SE=" %16.12g _se[y2_sub:1.Class#c.x1]',
      "svy: fmm 2 if sub == 1, nolog: regress y2_sub x1",
      'display "FMM2IF_NPSU=" %16.12g e(N_psu)',
      'display "FMM2IF_DFR=" %16.12g e(df_r)',
      'display "FMM2IF_SE=" %16.12g _se[y2_sub:1.Class#c.x1]',
      # svy without pweight
      "svyset psu, strata(strata)",
      "svy, subpop(sub): fmm 1, nolog: regress y1 x1",
      'display "NOPW_NPSU=" %16.12g e(N_psu)',
      'display "NOPW_DFR=" %16.12g e(df_r)',
      'display "NOPW_NSUB=" %16.12g e(N_sub)',
      # margins <marginlist>, dydx(x1 x2) unique prefixed column labels
      "fmm 2, nolog: regress y2 x1 x2 i.sex",
      "margins sex, dydx(x1) predict(mu)",
      'display "S1_0=" %16.12g el(r(b),1,1)',
      'display "S1_1=" %16.12g el(r(b),1,2)',
      "matrix ms1 = r(b)",
      'local cn_s1 : colnames ms1',
      'display "CN_S1=" "`cn_s1\'"',
      "margins sex, dydx(x2) predict(mu)",
      'display "S2_0=" %16.12g el(r(b),1,1)',
      'display "S2_1=" %16.12g el(r(b),1,2)',
      "margins sex, dydx(x1 x2) predict(mu)",
      "matrix mb = r(b)",
      'local cn_multi : colnames mb',
      'display "CN_MULTI=" "`cn_multi\'"',
      'display "IDX_X1_0=" colnumb(mb, "x1#0.sex")',
      'display "IDX_X1_1=" colnumb(mb, "x1#1.sex")',
      'display "IDX_X2_0=" colnumb(mb, "x2#0.sex")',
      'display "IDX_X2_1=" colnumb(mb, "x2#1.sex")',
      'display "MB_X1_0=" %16.12g el(mb,1,1)',
      'display "MB_X1_1=" %16.12g el(mb,1,2)',
      'display "MB_X2_0=" %16.12g el(mb,1,3)',
      'display "MB_X2_1=" %16.12g el(mb,1,4)',
      "margins sex, dydx(x1 x2) at(x1=(0 1)) predict(mu)",
      "matrix matm = r(b)",
      'local cn_at : colnames matm',
      'display "CN_AT=" "`cn_at\'"',
      'display "MATM_COLS=" colsof(matm)',
      "margins sex, dydx(x1 x2) predict(mu) post",
      'display "POST_X1_0=" %16.12g _b[x1#0.sex]',
      'display "POST_X2_1=" %16.12g _b[x2#1.sex]'
    ),
    dta_files = list("p3.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # svy, subpop(): fmm 1 matches svy, subpop(): regress
  expect_equal(manual_num(res, "FMM1_B1"), manual_num(res, "REG_B1"), tolerance = 1e-6)
  expect_equal(manual_num(res, "FMM1_SE1"), manual_num(res, "REG_SE1"), tolerance = 1e-6)
  expect_equal(manual_num(res, "FMM1_BC"), manual_num(res, "REG_BC"), tolerance = 1e-6)
  expect_equal(manual_num(res, "FMM1_SEC"), manual_num(res, "REG_SEC"), tolerance = 1e-6)
  expect_equal(manual_num(res, "FMM1_N"), manual_num(res, "REG_N"))
  expect_equal(manual_num(res, "FMM1_NSUB"), manual_num(res, "REG_NSUB"))
  expect_equal(manual_num(res, "FMM1_NSTR"), 2)
  expect_equal(manual_num(res, "FMM1_NPSU"), 8)
  expect_equal(manual_num(res, "FMM1_DFR"), 6)
  expect_equal(manual_num(res, "FMM1_NSTR"), manual_num(res, "REG_NSTR"))
  expect_equal(manual_num(res, "FMM1_NPSU"), manual_num(res, "REG_NPSU"))
  expect_equal(manual_num(res, "FMM1_DFR"), manual_num(res, "REG_DFR"))
  # 2-class subpop keeps empty PSUs vs if drops them
  expect_equal(manual_num(res, "FMM2_NSTR"), 2)
  expect_equal(manual_num(res, "FMM2_NPSU"), 8)
  expect_equal(manual_num(res, "FMM2_DFR"), 6)
  expect_equal(manual_num(res, "FMM2IF_NPSU"), 4)
  expect_equal(manual_num(res, "FMM2IF_DFR"), 2)
  expect_true(abs(manual_num(res, "FMM2_SE") - manual_num(res, "FMM2IF_SE")) > 1e-5)
  # svy without pweight
  expect_equal(manual_num(res, "NOPW_NPSU"), 8)
  expect_equal(manual_num(res, "NOPW_DFR"), 6)
  expect_equal(manual_num(res, "NOPW_NSUB"), sum(sub == 1L))
  # margins <marginlist>, dydx(x1 x2) column labels
  expect_identical(manual_tag(res, "CN_S1"), "0.sex 1.sex")
  expect_identical(manual_tag(res, "CN_MULTI"), "x1#0.sex x1#1.sex x2#0.sex x2#1.sex")
  expect_equal(manual_num(res, "IDX_X1_0"), 1)
  expect_equal(manual_num(res, "IDX_X1_1"), 2)
  expect_equal(manual_num(res, "IDX_X2_0"), 3)
  expect_equal(manual_num(res, "IDX_X2_1"), 4)
  expect_equal(manual_num(res, "MB_X1_0"), manual_num(res, "S1_0"), tolerance = 1e-7)
  expect_equal(manual_num(res, "MB_X1_1"), manual_num(res, "S1_1"), tolerance = 1e-7)
  expect_equal(manual_num(res, "MB_X2_0"), manual_num(res, "S2_0"), tolerance = 1e-7)
  expect_equal(manual_num(res, "MB_X2_1"), manual_num(res, "S2_1"), tolerance = 1e-7)
  cn_at_toks <- strsplit(trimws(manual_tag(res, "CN_AT")), "\\s+")[[1]]
  expect_equal(manual_num(res, "MATM_COLS"), 8)
  expect_equal(length(unique(cn_at_toks)), 8L)
  expect_identical(
    cn_at_toks,
    c("x1#1._at#0.sex", "x1#1._at#1.sex", "x1#2._at#0.sex", "x1#2._at#1.sex",
      "x2#1._at#0.sex", "x2#1._at#1.sex", "x2#2._at#0.sex", "x2#2._at#1.sex")
  )
  expect_equal(manual_num(res, "POST_X1_0"), manual_num(res, "S1_0"), tolerance = 1e-7)
  expect_equal(manual_num(res, "POST_X2_1"), manual_num(res, "S2_1"), tolerance = 1e-7)
})
