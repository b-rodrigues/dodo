# Regression tests covering critical, high, and lifecycle fixes across [MI].

test_that("C1: mi impute replace preserves other imputed and passive vars in flong, mlong, flongsep", {
  for (st in c("flong", "mlong", "flongsep fsrep")) {
    cleanup_cmd <- if (grepl("^flongsep", st)) "mi erase fsrep, clear" else character()
    res <- run_manual_example(c(
      "drop _all",
      "set obs 40",
      "set seed 42",
      "gen x1 = rnormal()",
      "gen x2 = rnormal()",
      "gen y1 = 1 + 0.5*x1 + 0.3*x2 + rnormal()",
      "gen y2 = 2 + 0.4*x1 - 0.2*x2 + rnormal()",
      "replace y1 = . in 1/6",
      "replace y2 = . in 4/10",
      paste("mi set", st),
      "mi register imputed y1 y2",
      "mi impute regress y1 x1 x2, add(3) rseed(101)",
      "mi passive: gen p1 = y1 * 2",
      "mi impute regress y2 x1 x2, replace rseed(202)",
      "mi convert flong, clear",
      "save out_c1.dta, replace",
      cleanup_cmd
    ))
    expect_equal(res$status, 0L, info = paste(st, res$output))
    d <- read_dta(file.path(res$workdir, "out_c1.dta"))
    m_gt0 <- d[d$`_mi_m` > 0, ]
    expect_true(all(is.finite(m_gt0$y1)), info = paste(st, "y1 wiped out"))
    expect_true(all(is.finite(m_gt0$y2)), info = paste(st, "y2 not imputed"))
    expect_true(all(is.finite(m_gt0$p1)), info = paste(st, "p1 passive wiped out"))
    expect_equal(m_gt0$p1, m_gt0$y1 * 2, tolerance = 1e-5, info = paste(st, "p1 drifted"))
  }
})

test_that("C2: mi xeq populates m > 0 rows in mlong style", {
  res <- run_manual_example(c(
    "use mheart1s20, clear",
    "quietly mi xeq: generate z_sq = bmi * 2",
    "save out_c2.dta, replace"
  ), data = "mheart1s20")
  expect_equal(res$status, 0L, info = res$output)
  d <- read_dta(file.path(res$workdir, "out_c2.dta"))
  m_gt0 <- d[d$`_mi_m` > 0, ]
  expect_true(nrow(m_gt0) > 0)
  expect_true(all(is.finite(m_gt0$z_sq)))
  expect_equal(as.numeric(m_gt0$z_sq), as.numeric(m_gt0$bmi) * 2, tolerance = 1e-5)
})

test_that("C3: monotone and chained handle == inside parenthesized equation options before =", {
  res <- run_manual_example(c(
    "use mheart6s0, clear",
    "mi impute monotone (reg) age bmi (logit if smokes==1) hightar = attack smokes hsgrad female, dryrun",
    "mi impute monotone (reg) age bmi (logit if smokes==1) hightar = attack smokes hsgrad female, add(3) rseed(99)",
    "display \"M_MONO=\" r(M)"
  ), data = "mheart6s0")
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "hightar: logit hightar")
  expect_manual_num_approx(res, "M_MONO", 3, tol = 0)

  res2 <- run_manual_example(c(
    "use mheartpois, clear",
    "mi set mlong",
    "mi register imputed npreg age",
    "mi impute chained (nbreg, conditional(if female==1)) npreg (reg) age = attack smokes bmi hsgrad, dryrun",
    "display \"OK=1\""
  ), data = "mheartpois")
  expect_equal(res2$status, 0L, info = res2$output)
  expect_manual_num_approx(res2, "OK", 1, tol = 0)
})

test_that("C4: mi predictnl evaluates nonlinear expressions, probit pr, and _b[] delta-method SEs", {
  # Probit predict(pr) oracle
  d <- read_dta(manual_data_path("mheart1s20"))
  get_comp <- function(m) rbind(d[d$`_mi_m` == 0 & d$`_mi_miss` == 0, ], d[d$`_mi_m` == m, ])
  fits_p <- lapply(1:20, function(m) {
    glm(attack ~ smokes + age + bmi + hsgrad + female, family = binomial(link = "probit"), data = get_comp(m))
  })
  ord <- c(2, 3, 4, 5, 6, 1)
  n0 <- sum(d$`_mi_m` == 0)
  p_q <- matrix(0, 20, n0)
  p_u <- matrix(0, 20, n0)
  for (m in 1:20) {
    cm <- get_comp(m)
    cm <- cm[order(cm$`_mi_id`), ]
    X <- cbind(as.matrix(cm[, c("smokes", "age", "bmi", "hsgrad", "female")]), 1)
    b <- coef(fits_p[[m]])[ord]
    y <- as.numeric(cm$attack)
    xb <- as.vector(X %*% b)
    pr <- pmin(pmax(pnorm(xb), 1e-15), 1 - 1e-15)
    dp <- dnorm(xb)
    r1 <- dp / pr
    r0 <- dp / (1 - pr)
    w_oim <- y * r1 * (r1 + xb) + (1 - y) * r0 * (r0 - xb)
    V <- solve(t(X) %*% (X * w_oim))
    vx <- rowSums((X %*% V) * X)
    p_q[m, ] <- pr
    p_u[m, ] <- dp^2 * vx
  }
  exp_pr <- colMeans(p_q)
  exp_W <- colMeans(p_u)
  exp_B <- apply(p_q, 2, var)
  exp_se <- sqrt(exp_W + (1 + 1 / 20) * exp_B)

  res <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate, saving(pmiest, replace): probit attack smokes age bmi hsgrad female",
    "mi predictnl pr_mi = predict(pr) using pmiest, se(pr_se)",
    "mi predictnl ex_mi = exp(predict(xb)) using pmiest, se(ex_se)",
    "mi predictnl b_mi = _b[age]*age / _b[smokes] using pmiest, se(b_se)",
    "save out_c4.dta, replace"
  ), data = "mheart1s20")
  expect_equal(res$status, 0L, info = res$output)
  out <- read_dta(file.path(res$workdir, "out_c4.dta"))
  m0 <- out[out$`_mi_m` == 0, ]
  m0 <- m0[order(m0$`_mi_id`), ]
  expect_equal(as.numeric(m0$pr_mi), exp_pr, tolerance = 1e-4)
  expect_equal(as.numeric(m0$pr_se), exp_se, tolerance = 1e-4)

  # Check exp(xb) and _b[age]*age/_b[smokes] against R oracle
  ex_q <- matrix(0, 20, n0)
  br_q <- matrix(0, 20, n0)
  br_u <- matrix(0, 20, n0)
  for (m in 1:20) {
    cm <- get_comp(m)
    cm <- cm[order(cm$`_mi_id`), ]
    X <- cbind(as.matrix(cm[, c("smokes", "age", "bmi", "hsgrad", "female")]), 1)
    b <- unname(coef(fits_p[[m]])[ord])
    y <- as.numeric(cm$attack)
    xb <- as.vector(X %*% b)
    pr <- pmin(pmax(pnorm(xb), 1e-15), 1 - 1e-15)
    dp <- dnorm(xb)
    r1 <- dp / pr
    r0 <- dp / (1 - pr)
    w_oim <- y * r1 * (r1 + xb) + (1 - y) * r0 * (r0 - xb)
    V <- solve(t(X) %*% (X * w_oim))
    ex_q[m, ] <- exp(as.vector(X %*% b))
    # g = b[2] * age / b[1]
    br_q[m, ] <- b[2] * cm$age / b[1]
    for (r in 1:n0) {
      gr <- c(-b[2] * cm$age[r] / (b[1]^2), cm$age[r] / b[1], 0, 0, 0, 0)
      br_u[m, r] <- drop(t(gr) %*% V %*% gr)
    }
  }
  expect_equal(as.numeric(m0$ex_mi), colMeans(ex_q), tolerance = 1e-3)
  expect_equal(as.numeric(m0$b_mi), colMeans(br_q), tolerance = 1e-3)
  exp_br_se <- sqrt(colMeans(br_u) + (1 + 1 / 20) * apply(br_q, 2, var))
  expect_equal(as.numeric(m0$b_se), exp_br_se, tolerance = 1e-3)

  # Unsupported predict() arg returns rc 198 instead of silent xb
  res_err <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate, saving(pmiest, replace): logit attack smokes age bmi hsgrad female",
    "capture mi predictnl bad = predict(bogus_stat) using pmiest",
    "display \"RC=\" _rc"
  ), data = "mheart1s20")
  expect_equal(res_err$status, 0L, info = res_err$output)
  expect_manual_num_approx(res_err, "RC", 198, tol = 0)
})

test_that("C5 & C6: stripe mismatch rc 459, ologit/stcox mi predict, and mlogit [eq]_b[] / _b[eq:x]", {
  # C5: ologit xb must NOT add /cut1, and stcox must NOT panic
  res_st <- run_manual_example(c(
    "use mdrugtrs25, clear",
    "mi stset studytime, failure(died)",
    "mi estimate, saving(stmi, replace): stcox drug age",
    "mi predict xb_st using stmi",
    "mi predict se_st using stmi, stdp",
    "save out_st.dta, replace"
  ), data = "mdrugtrs25")
  expect_equal(res_st$status, 0L, info = res_st$output)
  ds <- read_dta(file.path(res_st$workdir, "out_st.dta"))
  m0s <- ds[ds$`_mi_m` == 0, ]
  expect_true(all(is.finite(m0s$xb_st) & is.finite(m0s$se_st) & m0s$se_st > 0))

  res_ol <- run_manual_example(c(
    "use mheart4, clear",
    "mi set mlong",
    "mi register imputed alcohol",
    "mi impute ologit alcohol attack smokes age bmi female hsgrad, add(3) rseed(444)",
    "mi estimate, saving(olmi, replace): ologit alcohol attack smokes age bmi",
    "mi predict xb_ol using olmi",
    "mi predict se_ol using olmi, stdp",
    "save out_ol.dta, replace"
  ), data = "mheart4")
  expect_equal(res_ol$status, 0L, info = res_ol$output)
  dol <- read_dta(file.path(res_ol$workdir, "out_ol.dta"))
  m0ol <- dol[dol$`_mi_m` == 0, ]
  expect_true(all(is.finite(m0ol$xb_ol) & is.finite(m0ol$se_ol) & m0ol$se_ol > 0))

  # C6: mlogit multi-equation lookup _b[eq2:x] and [eq2]_b[x]
  res_ml <- run_manual_example(c(
    "use mheart3, clear",
    "mi set mlong",
    "mi register imputed marstatus",
    "mi impute mlogit marstatus attack smokes age bmi female hsgrad, add(3) rseed(555)",
    "mi estimate, saving(mlmi, replace): mlogit marstatus age smokes, baseoutcome(1)",
    "mi estimate (b2: _b[2:age]) (b3: _b[3:age]) (b3b: [3]_b[age]) using mlmi, nocoef",
    "matrix BQ = e(b_Q_mi)",
    "display \"DIFF23=\" (BQ[1,2] - BQ[1,1])",
    "display \"DIFF33=\" (BQ[1,3] - BQ[1,2])"
  ), data = "mheart3")
  expect_equal(res_ml$status, 0L, info = res_ml$output)
  expect_true(abs(manual_num(res_ml, "DIFF23")) > 1e-4)
  expect_equal(manual_num(res_ml, "DIFF33"), 0, tolerance = 1e-8)

  # C5: varying parameter stripes across imputations -> rc 459
  res_st_err <- run_manual_example(c(
    "drop _all",
    "input id y x1 x2",
    "1 1 0 1",
    "2 2 1 0",
    "3 3 0 0",
    "4 4 1 1",
    "5 5 0 1",
    "6 6 1 0",
    "end",
    "mi set flong",
    "mi register imputed x2",
    "mi set M = 2",
    "replace x2 = 0 if _mi_m == 1",
    "capture mi estimate, noupdate: regress y x1 x2",
    "display \"RC=\" _rc"
  ))
  expect_equal(res_st_err$status, 0L, info = res_st_err$output)
  expect_manual_num_approx(res_st_err, "RC", 459, tol = 0)
})

test_that("H1 & H2: savetrace()+by() rc 198 and ufmitest oracle for k=1 and k>1", {
  res_st_by <- run_manual_example(c(
    "use mheart8s0, clear",
    "capture mi impute chained (regress) bmi age = attack smokes hsgrad, chainonly by(female) savetrace(trbad, replace)",
    "display \"RC=\" _rc"
  ), data = "mheart8s0")
  expect_equal(res_st_by$status, 0L, info = res_st_by$output)
  expect_manual_num_approx(res_st_by, "RC", 198, tol = 0)

  # H2: ufmitest oracle on mhouses1993s30
  d <- read_dta(manual_data_path("mhouses1993s30"))
  get_comp <- function(m) rbind(d[d$`_mi_m` == 0 & d$`_mi_miss` == 0, ], d[d$`_mi_m` == m, ])
  fits <- lapply(1:30, function(m) lm(price ~ tax + sqft + age + nfeatures + ne + custom + corner, data = get_comp(m)))
  comb <- oracle_rubin_combine(lapply(fits, coef), lapply(fits, vcov), df_c = 109)
  o1_s <- oracle_mi_test_wald(comb$b[2], comb$W[2, 2, drop = FALSE], comb$B[2, 2, drop = FALSE], 30, df_c = 109, ufmitest = TRUE)
  o2_l <- oracle_mi_test_wald(comb$b[2:3], comb$W[2:3, 2:3], comb$B[2:3, 2:3], 30, nosmall = TRUE, ufmitest = TRUE)

  res_uf <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, ufmitest: regress price tax sqft age nfeatures ne custom corner",
    "mi test tax, ufmitest",
    "display \"F1=\" r(F)",
    "display \"DFR1=\" r(df_r)",
    "display \"P1=\" r(p)",
    "mi test tax sqft, ufmitest nosmall",
    "display \"F2=\" r(F)",
    "display \"DFR2=\" r(df_r)",
    "display \"P2=\" r(p)",
    "mi test, constant",
    "display \"DFC=\" r(df)"
  ), data = "mhouses1993s30")
  expect_equal(res_uf$status, 0L, info = res_uf$output)
  expect_manual_num_approx(res_uf, "F1", o1_s$F, tol = 0.05)
  expect_manual_num_approx(res_uf, "DFR1", o1_s$df_r, tol = 0.2)
  expect_manual_num_approx(res_uf, "P1", o1_s$p, tol = 5e-4)
  expect_manual_num_approx(res_uf, "F2", o2_l$F, tol = 0.05)
  expect_manual_num_approx(res_uf, "DFR2", o2_l$df_r, tol = 0.5)
  expect_manual_num_approx(res_uf, "P2", o2_l$p, tol = 5e-4)
  expect_manual_num_approx(res_uf, "DFC", 1, tol = 0)
})

test_that("H3, H4, H5, H6: separation, ridge/initmcmc, shuffled flong, using boundary, and error safety", {
  # H3: separation error (rc 498) without augment/force, succeeds with augment
  res_sep <- run_manual_example(c(
    "use mheart10s0, clear",
    "capture mi impute logit hightar smokes attack age bmi, add(3) rseed(11)",
    "display \"RC_NOAUG=\" _rc",
    "mi impute logit hightar i.smokes attack age bmi, add(3) augment force rseed(11)",
    "display \"PP_AUG=\" r(pp)",
    "display \"M_AUG=\" r(M)"
  ), data = "mheart10s0")
  expect_equal(res_sep$status, 0L, info = res_sep$output)
  expect_manual_num_approx(res_sep, "RC_NOAUG", 498, tol = 0)
  expect_manual_num_approx(res_sep, "PP_AUG", 1, tol = 0)
  expect_manual_num_approx(res_sep, "M_AUG", 3, tol = 0)

  # H4: mvn savewlf m labels & initmcmc(cc)
  res_mvn <- run_manual_example(c(
    "use mvnexample0, clear",
    "mi impute mvn x1-x3, add(3) prior(ridge, df(0.1)) burnin(5) burnbetween(3) initmcmc(cc) savewlf(wlf_t, replace) rseed(123)",
    "display \"INITMCMC=\" r(init_mcmc)",
    "use wlf_t, clear",
    "save out_wlf.dta, replace"
  ), data = "mvnexample0")
  expect_equal(res_mvn$status, 0L, info = res_mvn$output)
  expect_equal(manual_tag(res_mvn, "INITMCMC"), "cc")
  wlf <- read_dta(file.path(res_mvn$workdir, "out_wlf.dta"))
  expect_equal(nrow(wlf), 5L + 2L * 3L) # burnin + (M-1)*burnbetween = 11
  expect_true(all(wlf$m[wlf$iter <= 0] == 1))
  expect_equal(as.numeric(wlf$m[wlf$iter > 0]), c(2, 2, 2, 3, 3, 3))

  # H5: mi predict with non-contiguous _mi_id and shuffled flong rows
  res_id <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi convert flong, clear",
    "drop if _mi_id <= 3",
    "mi update",
    "set seed 99",
    "gen _shuf = runiform()",
    "sort _shuf",
    "drop _shuf",
    "mi estimate, saving(shmi, replace): regress price tax sqft age",
    "mi predict xb_s using shmi",
    "mi predictnl pr_s = predict(xb) using shmi",
    "save out_shuf.dta, replace"
  ), data = "mhouses1993s30")
  expect_equal(res_id$status, 0L, info = res_id$output)
  dsh <- read_dta(file.path(res_id$workdir, "out_shuf.dta"))
  m0sh <- dsh[dsh$`_mi_m` == 0, ]
  expect_true(all(is.finite(m0sh$xb_s)))
  expect_equal(as.numeric(m0sh$xb_s), as.numeric(m0sh$pr_s), tolerance = 1e-4)

  # H6: variable name containing 'using' ("housing_id") and dataset intact after failed mi merge
  res_h6 <- run_manual_example(c(
    "drop _all",
    "input housing_id z",
    "1 10",
    "2 20",
    "3 30",
    "end",
    "save u_h6.dta, replace",
    "drop _all",
    "input housing_id x",
    "1 1",
    "2 .",
    "3 3",
    "end",
    "mi set wide",
    "mi register imputed x",
    "mi set M = 2",
    "mi merge 1:1 housing_id using u_h6.dta",
    "display \"Z1=\" z[1]",
    "capture mi merge 1:1 housing_id using nonexistent_file.dta",
    "display \"RC_BAD=\" _rc",
    "mi query",
    "display \"ST=\" r(style)",
    "display \"N_AFTER=\" _N"
  ))
  expect_equal(res_h6$status, 0L, info = res_h6$output)
  expect_manual_num_approx(res_h6, "Z1", 10, tol = 0)
  expect_true(manual_num(res_h6, "RC_BAD") != 0)
  expect_equal(manual_tag(res_h6, "ST"), "wide")
  expect_manual_num_approx(res_h6, "N_AFTER", 3, tol = 0)
})

test_that("Medium/Low: overwrite guards, replay cache, reshape collision, passive quietly, set/drop/frame", {
  # Overwrite guard rc 602 on saving()
  res_ov <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, saving(ovtest): regress price tax sqft",
    "capture mi estimate, saving(ovtest): regress price tax sqft",
    "display \"RC_OV=\" _rc",
    "mi estimate, nosmall ufmitest level(90): regress price tax sqft",
    "display \"U1=\" e(ufmi_mi)",
    "display \"L1=\" e(cilevel_mi)",
    "mi estimate, vartable",
    "display \"U2=\" e(ufmi_mi)",
    "display \"L2=\" e(cilevel_mi)"
  ), data = "mhouses1993s30")
  expect_equal(res_ov$status, 0L, info = res_ov$output)
  expect_manual_num_approx(res_ov, "RC_OV", 602, tol = 0)
  expect_manual_num_approx(res_ov, "U1", 1, tol = 0)
  expect_manual_num_approx(res_ov, "L1", 90, tol = 0)
  expect_manual_num_approx(res_ov, "U2", 1, tol = 0)
  expect_manual_num_approx(res_ov, "L2", 90, tol = 0)

  # Reshape prefix collision: x_base must stay regular and NOT become imputed
  res_rs <- run_manual_example(c(
    "drop _all",
    "input i j x x_base",
    "1 1 1.0 9",
    "1 2 . 9",
    "2 1 3.0 8",
    "2 2 4.0 8",
    "end",
    "mi set wide",
    "mi register imputed x",
    "mi register regular x_base",
    "mi set M = 2",
    "mi reshape wide x, i(i) j(j)",
    "mi describe",
    "display \"IVARS=\" r(ivars)",
    "display \"RVARS=\" r(rvars)"
  ))
  expect_equal(res_rs$status, 0L, info = res_rs$output)
  expect_equal(manual_tag(res_rs, "IVARS"), "x1 x2")
  expect_equal(manual_tag(res_rs, "RVARS"), "x_base")

  # mi passive: quietly replace & mi set on already-set & drop _all & frame change
  res_lc <- run_manual_example(c(
    "use miproto.dta, clear",
    "mi passive: gen d = a * b",
    "mi passive: quietly replace d = d + 10",
    "capture mi set flong",
    "display \"RC_SET=\" _rc",
    "frame create other",
    "frame change other",
    "mi query",
    "display \"ST_OTHER=[\" r(style) \"]\"",
    "frame change default",
    "mi query",
    "display \"ST_DEF=\" r(style)",
    "display \"D1_2=\" _1_d[2]",
    "drop _all",
    "mi query",
    "display \"ST_DROP=[\" r(style) \"]\""
  ), data = "miproto")
  expect_equal(res_lc$status, 0L, info = res_lc$output)
  expect_manual_num_approx(res_lc, "RC_SET", 198, tol = 0)
  expect_equal(manual_tag(res_lc, "ST_OTHER"), "[]")
  expect_equal(manual_tag(res_lc, "ST_DEF"), "wide")
  expect_equal(manual_num(res_lc, "D1_2"), 4 * 4.5 + 10, tolerance = 1e-5)
  expect_equal(manual_tag(res_lc, "ST_DROP"), "[]")
})

test_that("Review 2: logit offset alignment with missing RHS covariates (via mi impute logit)", {
  set.seed(202612)
  n <- 80
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  off <- rnorm(n, 0, 0.5)
  eta <- -0.3 + 0.8 * x1 - 0.5 * x2 + off
  y <- rbinom(n, 1, 1 / (1 + exp(-eta)))
  # Missing RHS covariates after rows with non-missing y and offset
  x1[c(1, 5, 12, 23, 40)] <- NA
  y[c(79, 80)] <- NA
  df <- data.frame(y = y, x1 = x1, x2 = x2, off = off)

  tmp_dta <- tempfile(fileext = ".dta")
  on.exit(unlink(tmp_dta), add = TRUE)
  haven::write_dta(df, tmp_dta)

  res <- run_manual_example(c(
    sprintf("use \"%s\", clear", tmp_dta),
    "mi set wide",
    "mi register imputed y",
    "mi impute logit y x1 x2, offset(off) add(2) rseed(123)",
    "display \"M_OFF=\" r(M)"
  ))
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "M_OFF", 2, tol = 0)
})

test_that("Review 2: subsample replace preserves out-of-sample imputations across all 4 styles", {
  for (st in c("wide", "flong", "mlong", "flongsep fssub")) {
    cleanup_cmd <- if (grepl("^flongsep", st)) "mi erase fssub, clear" else character()
    res <- run_manual_example(c(
      "drop _all",
      "set obs 60",
      "set seed 77",
      "gen female = (_n > 30)",
      "gen x = rnormal()",
      "gen y = 1 + 0.5*x + rnormal()",
      "replace y = . in 1/6",
      "replace y = . in 31/36",
      paste("mi set", st),
      "mi register imputed y",
      "mi impute regress y x if female==0, add(3) rseed(101)",
      "mi impute regress y x if female==1, replace rseed(202)",
      "mi convert flong, clear",
      "save out_subrep.dta, replace",
      cleanup_cmd
    ))
    expect_equal(res$status, 0L, info = paste(st, res$output))
    d <- read_dta(file.path(res$workdir, "out_subrep.dta"))
    m_gt0 <- d[d$`_mi_m` > 0, ]
    expect_true(all(is.finite(m_gt0$y)), info = paste(st, "out-of-sample female==0 y reset to NA"))
  }
})

test_that("Review 2: unregistered target rc 198, intreg _mi_miss in wide/flongsep, and offset() method guard", {
  # Unregistered non-intreg target -> rc 198
  res_unreg <- run_manual_example(c(
    "use mheart1s0, clear",
    "mi unregister bmi",
    "capture mi impute regress bmi attack smokes age hsgrad female, add(2)",
    "display \"RC_UNREG=\" _rc"
  ), data = "mheart1s0")
  expect_equal(res_unreg$status, 0L, info = res_unreg$output)
  expect_manual_num_approx(res_unreg, "RC_UNREG", 198, tol = 0)

  # intreg sets _mi_miss == 1 on incomplete rows in wide and flongsep
  for (st in c("wide", "flongsep fsint")) {
    cleanup_cmd <- if (grepl("^flongsep", st)) "mi erase fsint, clear" else character()
    res_ir <- run_manual_example(c(
      "use mheartintreg, clear",
      paste("mi set", st),
      "mi impute intreg newbmi attack smokes age hsgrad female, add(2) ll(lbmi) ul(ubmi) rseed(123)",
      "save out_ir.dta, replace",
      cleanup_cmd
    ), data = "mheartintreg")
    expect_equal(res_ir$status, 0L, info = paste(st, res_ir$output))
    d <- read_dta(file.path(res_ir$workdir, "out_ir.dta"))
    expect_true("_mi_miss" %in% names(d), info = st)
    expect_true(sum(d$`_mi_miss` == 1, na.rm = TRUE) > 0, info = st)
  }

  # offset() rejected on regress, pmm, mlogit -> rc 198
  res_off <- run_manual_example(c(
    "use mheart1s0, clear",
    "capture mi impute regress bmi attack smokes age, add(2) offset(age)",
    "display \"RC_REG=\" _rc",
    "capture mi impute pmm bmi attack smokes age, add(2) knn(3) offset(age)",
    "display \"RC_PMM=\" _rc",
    "use mheart3, clear",
    "mi set mlong",
    "mi register imputed marstatus",
    "capture mi impute mlogit marstatus attack smokes age, add(2) offset(age)",
    "display \"RC_ML=\" _rc"
  ), data = c("mheart1s0", "mheart3"))
  expect_equal(res_off$status, 0L, info = res_off$output)
  expect_manual_num_approx(res_off, "RC_REG", 198, tol = 0)
  expect_manual_num_approx(res_off, "RC_PMM", 198, tol = 0)
  expect_manual_num_approx(res_off, "RC_ML", 198, tol = 0)
})

test_that("Review 2: mi predictnl xb(#1)/nooffset, mlogit equation(#2)/rc 303, unknown opt rc 198, esampvaryok", {
  res_p <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate, saving(pm_r2, replace): logit attack smokes age bmi hsgrad female",
    "mi predictnl xb0 = predict(xb) using pm_r2, se(se0)",
    "mi predictnl xb1 = xb(#1) using pm_r2, se(se1)",
    "mi predictnl xbn = predict(xb, nooffset) using pm_r2, se(sen)",
    "capture mi predict bad using pm_r2, bogusopt",
    "display \"RC_BAD1=\" _rc",
    "capture mi predictnl bad2 = predict(xb) using pm_r2, bogusopt",
    "display \"RC_BAD2=\" _rc",
    "save out_pr2.dta, replace"
  ), data = "mheart1s20")
  expect_equal(res_p$status, 0L, info = res_p$output)
  d <- read_dta(file.path(res_p$workdir, "out_pr2.dta"))
  m0 <- d[d$`_mi_m` == 0, ]
  expect_equal(as.numeric(m0$xb1), as.numeric(m0$xb0), tolerance = 1e-5)
  expect_equal(as.numeric(m0$se1), as.numeric(m0$se0), tolerance = 1e-4)
  expect_true(all(is.finite(m0$se1) & m0$se1 > 0))
  expect_equal(as.numeric(m0$sen), as.numeric(m0$se0), tolerance = 1e-4)
  expect_manual_num_approx(res_p, "RC_BAD1", 198, tol = 0)
  expect_manual_num_approx(res_p, "RC_BAD2", 198, tol = 0)

  # mlogit equation(#2) matches equation(2) including intercept; equation(bad) -> rc 303
  res_ml <- run_manual_example(c(
    "use mheart3, clear",
    "mi set mlong",
    "mi register imputed marstatus",
    "mi impute mlogit marstatus attack smokes age bmi female hsgrad, add(3) rseed(555)",
    "mi estimate, saving(ml_r2, replace): mlogit marstatus age smokes, baseoutcome(1)",
    "mi predict p_eq2 using ml_r2, equation(2)",
    "mi predict p_hash2 using ml_r2, equation(#2)",
    "capture mi predict p_bad using ml_r2, equation(nonexistent)",
    "display \"RC_EQ=\" _rc",
    "save out_mlr2.dta, replace"
  ), data = "mheart3")
  expect_equal(res_ml$status, 0L, info = res_ml$output)
  dml <- read_dta(file.path(res_ml$workdir, "out_mlr2.dta"))
  m0m <- dml[dml$`_mi_m` == 0, ]
  expect_equal(as.numeric(m0m$p_hash2), as.numeric(m0m$p_eq2), tolerance = 1e-6)
  expect_manual_num_approx(res_ml, "RC_EQ", 303, tol = 0)
})

test_that("Review 2: augment i. factor levels, missing predictor rc 498, errorok, dftable mce, passive guard, reshape j(), monotone custom", {
  # Missing predictor without force -> rc 498; with force -> succeeds
  res_mp <- run_manual_example(c(
    "drop _all",
    "set obs 30",
    "set seed 12",
    "gen x = rnormal()",
    "gen y = 1 + x + rnormal()",
    "replace y = . in 1/4",
    "replace x = . in 2",
    "mi set wide",
    "mi register imputed y",
    "capture mi impute regress y x, add(2) rseed(1)",
    "display \"RC_NOF=\" _rc",
    "mi impute regress y x, add(2) force rseed(1)",
    "display \"M_F=\" r(M)"
  ))
  expect_equal(res_mp$status, 0L, info = res_mp$output)
  expect_manual_num_approx(res_mp, "RC_NOF", 498, tol = 0)
  expect_manual_num_approx(res_mp, "M_F", 2, tol = 0)

  # dftable mcerror prints MCE note and rows
  res_df <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, dftable mcerror: regress price tax sqft age",
    "display \"DONE=1\""
  ), data = "mhouses1993s30")
  expect_equal(res_df$status, 0L, info = res_df$output)
  expect_manual_output_match(res_df, "Monte Carlo error estimates")

  # mi passive: replace rejects imputed var BEFORE mutating m=0 in wide & flongsep
  for (st in c("wide", "flongsep fspas")) {
    cleanup_cmd <- if (grepl("^flongsep", st)) "mi erase fspas, clear" else character()
    res_pw <- run_manual_example(c(
      "drop _all",
      "input id y x",
      "1 10 1",
      "2 . 2",
      "3 30 3",
      "end",
      paste("mi set", st),
      "mi register imputed y",
      "mi set M = 2",
      "capture mi passive: replace y = 999",
      "display \"RC_PAS=\" _rc",
      "display \"Y1=\" y[1]",
      cleanup_cmd
    ))
    expect_equal(res_pw$status, 0L, info = paste(st, res_pw$output))
    expect_manual_num_approx(res_pw, "RC_PAS", 198, tol = 0)
    expect_manual_num_approx(res_pw, "Y1", 10, tol = 0)
  }

  # mi reshape with extra tokens in j()
  res_rj <- run_manual_example(c(
    "drop _all",
    "input i j x",
    "1 1 1.0",
    "1 2 .",
    "2 1 3.0",
    "2 2 4.0",
    "end",
    "mi set wide",
    "mi register imputed x",
    "mi set M = 2",
    "mi reshape wide x, i(i) j(j 1 2)",
    "mi describe",
    "display \"IVARS=\" r(ivars)"
  ))
  expect_equal(res_rj$status, 0L, info = res_rj$output)
  expect_equal(manual_tag(res_rj, "IVARS"), "x1 x2")

  # mi impute monotone, custom enforces order (rc 459) and accepts '='
  res_mc <- run_manual_example(c(
    "use mheart5s0, clear",
    "capture mi impute monotone (regress bmi = attack smokes) (regress age = bmi attack smokes), custom add(2) rseed(1)",
    "display \"RC_ORD=\" _rc",
    "mi impute monotone (regress age = attack smokes) (regress bmi = age attack smokes), custom add(2) rseed(1)",
    "display \"M_EQ=\" r(M)"
  ), data = "mheart5s0")
  expect_equal(res_mc$status, 0L, info = res_mc$output)
  expect_manual_num_approx(res_mc, "RC_ORD", 459, tol = 0)
  expect_manual_num_approx(res_mc, "M_EQ", 2, tol = 0)

  # augment with i. factor predictor does not create bogus fractional factor levels
  res_aug <- run_manual_example(c(
    "use mheart10s0, clear",
    "mi impute logit hightar i.smokes attack age bmi, add(3) augment force rseed(11)",
    "display \"PP=\" r(pp)",
    "display \"M_AUG=\" r(M)",
    "save out_aug.dta, replace"
  ), data = "mheart10s0")
  expect_equal(res_aug$status, 0L, info = res_aug$output)
  expect_manual_num_approx(res_aug, "PP", 1, tol = 0)
  expect_manual_num_approx(res_aug, "M_AUG", 3, tol = 0)
  daug <- read_dta(file.path(res_aug$workdir, "out_aug.dta"))
  ht_gt0 <- daug$hightar[daug$`_mi_m` > 0]
  expect_true(any(is.finite(ht_gt0)) && all(ht_gt0[is.finite(ht_gt0)] %in% c(0, 1)))

  # mi estimate using rejects failed .ster unless errorok
  res_eok <- run_manual_example(c(
    "drop _all",
    "input id y x",
    "1 10 1",
    "2 20 2",
    "3 30 3",
    "4 40 4",
    "5 50 5",
    "6 60 6",
    "end",
    "mi set flong",
    "mi register imputed y",
    "mi set M = 3",
    "replace y = . if _mi_m == 2",
    "mi estimate, noupdate errorok saving(eok_t, replace): regress y x",
    "capture mi estimate using eok_t",
    "display \"RC_NOEOK=\" _rc",
    "mi estimate using eok_t, errorok",
    "display \"M_EOK=\" e(M_mi)"
  ))
  expect_equal(res_eok$status, 0L, info = res_eok$output)
  expect_true(manual_num(res_eok, "RC_NOEOK") != 0)
  expect_manual_num_approx(res_eok, "M_EOK", 2, tol = 0)

  # mi predict esampvaryok allows varying prediction samples
  res_ev <- run_manual_example(c(
    "drop _all",
    "set obs 40",
    "set seed 31",
    "gen x = rnormal()",
    "gen y = 1 + x + rnormal()",
    "gen z = rnormal()",
    "replace x = . in 1/4",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y z, add(3) rseed(31)",
    "mi estimate, saving(ev_t, replace): regress y x",
    "replace x = . if _mi_id == 1 & _mi_m == 1",
    "capture mi predict pv_bad using ev_t",
    "display \"RC_EVBAD=\" _rc",
    "mi predict pv_ok using ev_t, esampvaryok",
    "display \"EV_OK=1\""
  ))
  expect_equal(res_ev$status, 0L, info = res_ev$output)
  expect_manual_num_approx(res_ev, "RC_EVBAD", 459, tol = 0)
  expect_manual_num_approx(res_ev, "EV_OK", 1, tol = 0)
})

test_that("Review 3: early reg check, intreg subsample, mvn !force/N_imputed, conditional rc 459, predict guards/full-M/outcome(#k)", {
  # Unregistered var in mvn with savewlf(..., replace) fails rc 198 WITHOUT writing file
  res_mvn_reg <- run_manual_example(c(
    "use mvnexample0, clear",
    "mi unregister x1",
    "capture mi impute mvn x1-x3, add(2) savewlf(no_write_wlf, replace)",
    "display \"RC_MREG=\" _rc"
  ), data = "mvnexample0")
  expect_equal(res_mvn_reg$status, 0L, info = res_mvn_reg$output)
  expect_manual_num_approx(res_mvn_reg, "RC_MREG", 198, tol = 0)
  expect_false(file.exists(file.path(res_mvn_reg$workdir, "no_write_wlf.dta")))

  # Subsample intreg preserves out-of-sample point-observed rows in m > 0
  res_ir_sub <- run_manual_example(c(
    "use mheartintreg, clear",
    "mi set wide",
    "mi impute intreg newbmi attack smokes age hsgrad female if female==1, add(2) ll(lbmi) ul(ubmi) rseed(7)",
    "save out_ir_sub.dta, replace"
  ), data = "mheartintreg")
  expect_equal(res_ir_sub$status, 0L, info = res_ir_sub$output)
  dir_s <- read_dta(file.path(res_ir_sub$workdir, "out_ir_sub.dta"))
  oos_obs <- dir_s$female == 0 & is.finite(dir_s$newbmi)
  expect_true(any(oos_obs))
  expect_equal(as.numeric(dir_s$`_1_newbmi`[oos_obs]), as.numeric(dir_s$newbmi[oos_obs]), tolerance = 1e-5)

  # mvn with missing RHS predictor: rc 498 without force, succeeds with force & accurate N_imputed
  res_mvn_f <- run_manual_example(c(
    "drop _all",
    "set obs 40",
    "set seed 17",
    "gen z = rnormal()",
    "gen x1 = rnormal()",
    "gen x2 = rnormal()",
    "replace x1 = . in 1/5",
    "replace z = . in 2",
    "mi set wide",
    "mi register imputed x1 x2",
    "capture mi impute mvn x1 x2 = z, add(2) burnin(5) burnbetween(3) rseed(17)",
    "display \"RC_MVNNF=\" _rc",
    "mi impute mvn x1 x2 = z, add(2) burnin(5) burnbetween(3) force rseed(17)",
    "matrix NI = r(N_imputed)",
    "matrix NINC = r(N_incomplete)",
    "display \"NI1=\" NI[1,1]",
    "display \"NINC1=\" NINC[1,1]"
  ))
  expect_equal(res_mvn_f$status, 0L, info = res_mvn_f$output)
  expect_manual_num_approx(res_mvn_f, "RC_MVNNF", 498, tol = 0)
  expect_equal(manual_num(res_mvn_f, "NI1"), 4, tolerance = 0)
  expect_equal(manual_num(res_mvn_f, "NINC1"), 5, tolerance = 0)

  # conditional() constancy check -> rc 459 when out-of-sample values vary
  res_cc <- run_manual_example(c(
    "drop _all",
    "input id grp y x",
    "1 0 1 1",
    "2 0 2 2",
    "3 1 3 3",
    "4 1 . 4",
    "5 1 5 5",
    "end",
    "mi set wide",
    "mi register imputed y",
    "capture mi impute regress y x, add(2) conditional(if grp==1)",
    "display \"RC_CC=\" _rc"
  ))
  expect_equal(res_cc$status, 0L, info = res_cc$output)
  expect_manual_num_approx(res_cc, "RC_CC", 459, tol = 0)

  # mi predict extra token rc 198, existing var rc 110, full-M pooling under esampvaryok, outcome(#k) & rc 303
  res_pg <- run_manual_example(c(
    "drop _all",
    "set obs 40",
    "set seed 31",
    "gen x = rnormal()",
    "gen y = 1 + x + rnormal()",
    "gen z = rnormal()",
    "replace x = . in 1/4",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y z, add(3) rseed(31)",
    "mi estimate, saving(pg_t, replace): regress y x",
    "capture mi predict v1 v2 using pg_t",
    "display \"RC_EXTRA=\" _rc",
    "capture mi predict x using pg_t",
    "display \"RC_DUP=\" _rc",
    "capture mi predictnl y = predict(xb) using pg_t",
    "display \"RC_DUPNL=\" _rc",
    "capture mi estimate, esample(x): regress y x",
    "display \"RC_DUPES=\" _rc",
    "replace x = . if _mi_id == 1 & _mi_m == 1",
    "mi predict pv_sc using pg_t, esampvaryok storecompleted",
    "save out_pg.dta, replace"
  ))
  expect_equal(res_pg$status, 0L, info = res_pg$output)
  expect_manual_num_approx(res_pg, "RC_EXTRA", 198, tol = 0)
  expect_manual_num_approx(res_pg, "RC_DUP", 110, tol = 0)
  expect_manual_num_approx(res_pg, "RC_DUPNL", 110, tol = 0)
  expect_manual_num_approx(res_pg, "RC_DUPES", 110, tol = 0)
  dpg <- read_dta(file.path(res_pg$workdir, "out_pg.dta"))
  expect_true(is.na(dpg$pv_sc[dpg$`_mi_m` == 0 & dpg$`_mi_id` == 1]))
  expect_true(is.finite(dpg$pv_sc[dpg$`_mi_m` == 2 & dpg$`_mi_id` == 1]))
  expect_true(is.finite(dpg$pv_sc[dpg$`_mi_m` == 3 & dpg$`_mi_id` == 1]))

  # outcome(#2) matches outcome(2); outcome(999) -> rc 303
  res_oc <- run_manual_example(c(
    "use mheart3, clear",
    "mi set mlong",
    "mi register imputed marstatus",
    "mi impute mlogit marstatus attack smokes age bmi female hsgrad, add(3) rseed(555)",
    "mi estimate, saving(ml_oc, replace): mlogit marstatus age smokes, baseoutcome(1)",
    "mi predictnl pr2 = predict(pr, outcome(2)) using ml_oc",
    "mi predictnl prh2 = predict(pr, outcome(#2)) using ml_oc",
    "capture mi predictnl prbad = predict(pr, outcome(999)) using ml_oc",
    "display \"RC_OC=\" _rc",
    "save out_oc.dta, replace"
  ), data = "mheart3")
  expect_equal(res_oc$status, 0L, info = res_oc$output)
  doc <- read_dta(file.path(res_oc$workdir, "out_oc.dta"))
  m0o <- doc[doc$`_mi_m` == 0, ]
  expect_equal(as.numeric(m0o$prh2), as.numeric(m0o$pr2), tolerance = 1e-6)
  expect_manual_num_approx(res_oc, "RC_OC", 303, tol = 0)

  # rc 601 missing ster, rc 119 unset noupdate, rc 198 mutually exclusive opts, rc 198 passive sysvar, bare # augment
  res_misc <- run_manual_example(c(
    "drop _all",
    "set obs 10",
    "gen y = _n",
    "gen x = _n * 2",
    "capture mi estimate, noupdate: regress y x",
    "display \"RC_UNSET=\" _rc",
    "capture mi estimate using does_not_exist_ster",
    "display \"RC_601=\" _rc",
    "mi set flong",
    "mi register imputed y",
    "mi set M = 3",
    "capture mi estimate, ni(2) imputations(1 2): regress y x",
    "display \"RC_MUTEX=\" _rc",
    "capture mi passive: replace _mi_miss = 0",
    "display \"RC_SYS=\" _rc",
    "use mheart10s0, clear",
    "mi impute logit hightar smokes#hsgrad attack age bmi, add(2) augment force rseed(11)",
    "display \"M_INT=\" r(M)"
  ), data = "mheart10s0")
  expect_equal(res_misc$status, 0L, info = res_misc$output)
  expect_manual_num_approx(res_misc, "RC_UNSET", 119, tol = 0)
  expect_manual_num_approx(res_misc, "RC_601", 601, tol = 0)
  expect_manual_num_approx(res_misc, "RC_MUTEX", 198, tol = 0)
  expect_manual_num_approx(res_misc, "RC_SYS", 198, tol = 0)
  expect_manual_num_approx(res_misc, "M_INT", 2, tol = 0)
})

test_that("Review 4 polish: stale mi_est_cache, flongsep m=0 persistence, predictnl ci() arity, dftable eform mcerror", {
  # 1. Stale mi_est_cache replay invalidated by non-MI estimation, clear results, and clear all
  res_cache <- run_manual_example(c(
    "drop _all",
    "set obs 30",
    "set seed 42",
    "gen x = rnormal()",
    "gen y = 1 + x + rnormal()",
    "replace x = . in 1/5",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y, add(3) rseed(42)",
    "mi estimate: regress y x",
    "capture mi estimate",
    "display \"RC_REPLAY_OK=\" _rc",
    "regress y x",
    "capture mi estimate",
    "display \"RC_AFTER_REG=\" _rc",
    "mi estimate: regress y x",
    "clear results",
    "capture mi estimate",
    "display \"RC_AFTER_CR=\" _rc",
    "mi estimate: regress y x",
    "clear all",
    "capture mi estimate",
    "display \"RC_AFTER_CA=\" _rc"
  ))
  expect_equal(res_cache$status, 0L, info = res_cache$output)
  expect_manual_num_approx(res_cache, "RC_REPLAY_OK", 0, tol = 0)
  expect_manual_num_approx(res_cache, "RC_AFTER_REG", 301, tol = 0)
  expect_manual_num_approx(res_cache, "RC_AFTER_CR", 301, tol = 0)
  expect_manual_num_approx(res_cache, "RC_AFTER_CA", 301, tol = 0)

  # 2. flongsep root <name>.dta persisted on disk after register, rename, update, and tsset
  res_fs <- run_manual_example(c(
    "drop _all",
    "input id t y x z",
    "1 1 1.0 2.0 3.0",
    "2 2 . 2.5 3.5",
    "3 3 3.0 3.0 4.0",
    "4 4 4.0 3.5 4.5",
    "5 5 5.0 4.0 5.0",
    "6 6 6.0 4.5 5.5",
    "end",
    "mi set flong",
    "mi register imputed y",
    "mi set M = 2",
    "mi convert flongsep fs_persist, clear",
    "mi register imputed z",
    "mi rename x x_ren",
    "mi update",
    "mi tsset t",
    "use fs_persist, clear",
    "confirm variable x_ren",
    "display \"CONFIRM_XREN=\" _rc",
    "display \"IVARS=\" \"`_dta[_mi_ivars]'\"",
    "display \"TVAR=\" \"`_dta[_TSpanel]'\" \"|\" \"`_dta[_TStvar]'\"",
    "mi query",
    "display \"Q_STYLE=\" r(style)",
    "mi erase fs_persist, clear"
  ))
  expect_equal(res_fs$status, 0L, info = res_fs$output)
  expect_manual_num_approx(res_fs, "CONFIRM_XREN", 0, tol = 0)
  ivars_val <- manual_tag(res_fs, "IVARS")
  expect_true(grepl("\\by\\b", ivars_val) && grepl("\\bz\\b", ivars_val), info = res_fs$output)
  expect_true(grepl("\\|t$", manual_tag(res_fs, "TVAR")), info = res_fs$output)
  expect_identical(manual_tag(res_fs, "Q_STYLE"), "flongsep")

  # 3. mi predictnl ci() arity validation -> rc 198
  res_ci <- run_manual_example(c(
    "drop _all",
    "set obs 30",
    "set seed 55",
    "gen x = rnormal()",
    "gen y = 1 + x + rnormal()",
    "replace x = . in 1/4",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y, add(3) rseed(55)",
    "mi estimate, saving(ci_t, replace): regress y x",
    "capture mi predictnl p1 = predict(xb) using ci_t, ci(lo)",
    "display \"RC_CI1=\" _rc",
    "capture mi predictnl p2 = predict(xb) using ci_t, ci(lo hi extra)",
    "display \"RC_CI3=\" _rc"
  ))
  expect_equal(res_ci$status, 0L, info = res_ci$output)
  expect_manual_num_approx(res_ci, "RC_CI1", 198, tol = 0)
  expect_manual_num_approx(res_ci, "RC_CI3", 198, tol = 0)

  # 4. mi estimate, or dftable mcerror aligns dftable point estimate/SE scale with eform MCE
  res_dfe <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate, or dftable mcerror: logit attack smokes age bmi hsgrad female"
  ), data = "mheart1s20")
  expect_equal(res_dfe$status, 0L, info = res_dfe$output)
  expect_manual_output_match(res_dfe, "Odds ratio")
  expect_manual_output_match(res_dfe, "Monte Carlo error estimates")
  or_smokes <- exp(1.198595)
  se_or_smokes <- or_smokes * 0.3578195
  mce_or_smokes <- or_smokes * 0.0068541
  lines <- strsplit(res_dfe$output, "\n", fixed = TRUE)[[1]]
  sm_idx <- grep("^\\s*smokes\\s*\\|", lines)[1]
  expect_true(!is.na(sm_idx), info = res_dfe$output)
  sm_nums <- as.numeric(strsplit(trimws(sub("^[^|]+\\|", "", lines[sm_idx])), "\\s+")[[1]])
  mce_nums <- as.numeric(strsplit(trimws(sub("^[^|]+\\|", "", lines[sm_idx + 1])), "\\s+")[[1]])
  expect_equal(sm_nums[1], or_smokes, tolerance = 5e-3)
  expect_equal(sm_nums[2], se_or_smokes, tolerance = 5e-3)
  expect_equal(mce_nums[1], mce_or_smokes, tolerance = 5e-3)
  expect_true(is.finite(mce_nums[5]) && is.finite(mce_nums[6]))
})

test_that("Review 5 audit: factor modeltest/df, sorted alignment, ster var remapping, xxxset, omit(i.), xeq/replace0, mi test, est restore, intreg stats, esample guards", {
  # High 1: i.var base level omitted from model F-test and df/rvi summaries; taxcut kept; 2:_cons excluded
  res_h1 <- run_manual_example(c(
    "use mheart1s20, clear",
    "mi estimate: logit attack i.smokes age bmi",
    "display \"H1_F=\" e(F_mi)",
    "display \"H1_DFM=\" e(df_m_mi)",
    "display \"H1_P=\" e(p_mi)",
    "display \"H1_DFMAX=\" e(df_max_mi)",
    "display \"H1_DFAVG=\" e(df_avg_mi)",
    "display \"H1_RVI=\" e(rvi_avg_mi)",
    "gen taxcut = age * 0.1 + bmi * 0.05",
    "mi estimate: regress attack taxcut age",
    "display \"TC_DFM=\" e(df_m_mi)",
    "use mheart3, clear",
    "mi set mlong",
    "mi register imputed marstatus",
    "mi impute mlogit marstatus attack smokes age bmi female hsgrad, add(3) rseed(123)",
    "mi estimate: mlogit marstatus age smokes, baseoutcome(1)",
    "display \"ML_DFM=\" e(df_m_mi)",
    "mi test age",
    "display \"MT_DF=\" r(df)",
    "display \"MT_F=\" r(F)",
    "use mheart1s20, clear",
    "mi estimate: logit attack i.smokes age",
    "display \"H1_DFM_L=\" e(df_m_mi)",
    "gen age2 = age",
    "mi estimate: regress attack age age2",
    "mi test age age2",
    "display \"MT_DROP=\" r(drop)",
    "display \"MT_DF2=\" r(df)"
  ), data = c("mheart1s20", "mheart3"))
  expect_equal(res_h1$status, 0L, info = res_h1$output)
  expect_true(is.finite(manual_num(res_h1, "H1_F")) && manual_num(res_h1, "H1_F") > 0)
  expect_equal(manual_num(res_h1, "H1_DFM"), 3, tolerance = 0)
  expect_true(is.finite(manual_num(res_h1, "H1_P")) && manual_num(res_h1, "H1_P") < 0.05)
  expect_true(manual_num(res_h1, "H1_DFMAX") < 1e9)
  expect_true(manual_num(res_h1, "H1_DFAVG") < 1e9)
  expect_true(is.finite(manual_num(res_h1, "H1_RVI")) && manual_num(res_h1, "H1_RVI") >= 0)
  expect_equal(manual_num(res_h1, "TC_DFM"), 2, tolerance = 0)
  expect_equal(manual_num(res_h1, "ML_DFM"), 4, tolerance = 0)
  expect_equal(manual_num(res_h1, "MT_DF"), 2, tolerance = 0)
  expect_true(is.finite(manual_num(res_h1, "MT_F")) && manual_num(res_h1, "MT_F") > 0)
  expect_equal(manual_num(res_h1, "MT_DROP"), 1, tolerance = 0)
  expect_equal(manual_num(res_h1, "MT_DF2"), 1, tolerance = 0)

  # High 2: sorted mlong & flong datasets preserve m=0 vs m>0 alignment across mi convert wide
  for (st in c("flong", "mlong")) {
    res_sort <- run_manual_example(c(
      "drop _all",
      "input id x y",
      "1 30 1",
      "2 10 .",
      "3 50 3",
      "4 20 .",
      "5 40 5",
      "end",
      paste("mi set", st),
      "mi register imputed y",
      "mi impute regress y x, add(2) rseed(99)",
      "save orig_imp.dta, replace",
      "sort x",
      "mi convert wide, clear",
      "save conv_sorted.dta, replace"
    ))
    expect_equal(res_sort$status, 0L, info = res_sort$output)
    orig <- read_dta(file.path(res_sort$workdir, "orig_imp.dta"))
    conv <- read_dta(file.path(res_sort$workdir, "conv_sorted.dta"))
    for (uid in c(2, 4)) {
      orig_m1 <- orig$y[orig$id == uid & orig$`_mi_m` == 1]
      conv_m1 <- conv$`_1_y`[conv$id == uid]
      expect_equal(as.numeric(conv_m1), as.numeric(orig_m1), tolerance = 1e-10)
    }
  }

  # High 3: .ster variable remapping after mi convert shifts column positions; missing var -> rc 111
  res_ster <- run_manual_example(c(
    "drop _all",
    "set obs 30",
    "set seed 77",
    "gen x = rnormal()",
    "gen y = 2 + 1.5 * x + rnormal()",
    "replace x = . in 1/5",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y, add(3) rseed(77)",
    "mi passive: gen p = x * 2 + 1",
    "mi estimate, saving(ster_shift, replace): regress y x p",
    "mi predict yh_pre using ster_shift",
    "mi convert mlong, clear",
    "mi predict yh_post using ster_shift",
    "mi predictnl yh_nl = predict(xb) using ster_shift",
    "save shifted_out.dta, replace",
    "drop p",
    "capture mi predict yh_bad using ster_shift",
    "display \"RC_MISS_VAR=\" _rc"
  ))
  expect_equal(res_ster$status, 0L, info = res_ster$output)
  dsh <- read_dta(file.path(res_ster$workdir, "shifted_out.dta"))
  m0sh <- dsh[dsh$`_mi_m` == 0, ]
  expect_equal(as.numeric(m0sh$yh_post), as.numeric(m0sh$yh_pre), tolerance = 1e-10)
  expect_equal(as.numeric(m0sh$yh_nl), as.numeric(m0sh$yh_pre), tolerance = 1e-10)
  expect_manual_num_approx(res_ster, "RC_MISS_VAR", 111, tol = 0)

  # Medium 1: re-running mi stset updates existing _t/_d on m=0 & m>0; mi tsset, clear removes chars (incl. flongsep)
  res_xxx <- run_manual_example(c(
    "drop _all",
    "input id t d x",
    "1 10 1 1.0",
    "2 20 0 .",
    "3 30 1 3.0",
    "4 40 1 4.0",
    "end",
    "gen t2 = t / 2",
    "mi set flong",
    "mi register imputed x",
    "mi set M = 2",
    "mi stset t, failure(d==1)",
    "mi stset t2, failure(d==0)",
    "display \"T_M0=\" _t[1]",
    "display \"T_M1=\" _t[5]",
    "display \"D_M0=\" _d[1]",
    "display \"D_M1=\" _d[5]",
    "mi convert flongsep fs_ts, clear",
    "mi tsset id",
    "mi tsset, clear",
    "use fs_ts, clear",
    "display \"TSTVAR=[\" \"`_dta[_TStvar]'\" \"]\"",
    "use _1_fs_ts, clear",
    "display \"TSTVAR1=[\" \"`_dta[_TStvar]'\" \"]\"",
    "use fs_ts, clear",
    "mi erase fs_ts, clear"
  ))
  expect_equal(res_xxx$status, 0L, info = res_xxx$output)
  expect_manual_num_approx(res_xxx, "T_M0", 5.0, tol = 1e-8)
  expect_manual_num_approx(res_xxx, "T_M1", 5.0, tol = 1e-8)
  expect_manual_num_approx(res_xxx, "D_M0", 0.0, tol = 0)
  expect_manual_num_approx(res_xxx, "D_M1", 0.0, tol = 0)
  expect_identical(manual_tag(res_xxx, "TSTVAR"), "[]")
  expect_identical(manual_tag(res_xxx, "TSTVAR1"), "[]")

  # Medium 2: empty sample rc 2000 for nbreg constant & var-limit truncreg; omit(i.marstatus) in chained
  res_m2 <- run_manual_example(c(
    "drop _all",
    "input y x lo hi",
    "1 1 0 10",
    ". 2 0 10",
    ". 3 0 10",
    "end",
    "mi set wide",
    "mi register imputed y",
    "capture mi impute nbreg y x if x > 1, add(1) dispersion(constant)",
    "display \"RC_NB_EMPTY=\" _rc",
    "capture mi impute truncreg y x if x > 1, add(1) ll(lo) ul(hi)",
    "display \"RC_TR_EMPTY=\" _rc",
    "use mheart3, clear",
    "mi set wide",
    "mi register imputed marstatus bmi",
    "mi impute chained (mlogit) marstatus (regress, omit(i.marstatus)) bmi = attack age, dryrun"
  ), data = "mheart3")
  expect_equal(res_m2$status, 0L, info = res_m2$output)
  expect_manual_num_approx(res_m2, "RC_NB_EMPTY", 2000, tol = 0)
  expect_manual_num_approx(res_m2, "RC_TR_EMPTY", 2000, tol = 0)
  bmi_line <- grep("bmi:\\s+regress", strsplit(res_m2$output, "\n", fixed = TRUE)[[1]], value = TRUE)
  expect_true(length(bmi_line) >= 1, info = res_m2$output)
  expect_false(any(grepl("marstatus", bmi_line)), info = paste(bmi_line, collapse = "\n"))

  # Medium 3: mi xeq drop/rename/drop-if across wide, flong, mlong; mi replace0 guards & rollback
  for (st in c("wide", "flong", "mlong")) {
    res_xeq <- run_manual_example(c(
      "drop _all",
      "input id x y tmpvar",
      "1 1 10 99",
      "2 2 . 98",
      "3 3 30 97",
      "4 4 40 96",
      "end",
      paste("mi set", st),
      "mi register imputed y",
      "mi set M = 2",
      "mi xeq: drop tmpvar",
      "capture confirm variable tmpvar",
      "display \"RC_DROP=\" _rc",
      "mi xeq: rename x x_new",
      "capture confirm variable x_new",
      "display \"RC_REN=\" _rc",
      "mi xeq: drop if id == 1",
      "count",
      "display \"N_AFTER=\" r(N)"
    ))
    expect_equal(res_xeq$status, 0L, info = res_xeq$output)
    expect_true(manual_num(res_xeq, "RC_DROP") != 0, info = st)
    expect_equal(manual_num(res_xeq, "RC_REN"), 0, tolerance = 0, info = st)
    expect_true(manual_num(res_xeq, "N_AFTER") < ifelse(st == "wide", 4, ifelse(st == "flong", 12, 6)), info = st)
  }

  res_r0 <- run_manual_example(c(
    "drop _all",
    "input id y",
    "1 10",
    "2 20",
    "end",
    "save unset_u.dta, replace",
    "drop _all",
    "input id y",
    "1 1",
    "1 2",
    "end",
    "mi set flong",
    "mi register imputed y",
    "mi set M = 1",
    "save dup_u.dta, replace",
    "drop _all",
    "input id y",
    "1 99",
    "2 88",
    "end",
    "capture mi replace0 using unset_u.dta, id(id)",
    "display \"RC_R0_UNSET=\" _rc",
    "display \"KEEP_Y1=\" y[1]",
    "capture mi replace0 using dup_u.dta, id(id)",
    "display \"RC_R0_DUP=\" _rc",
    "display \"KEEP_Y2=\" y[2]"
  ))
  expect_equal(res_r0$status, 0L, info = res_r0$output)
  expect_manual_num_approx(res_r0, "RC_R0_UNSET", 119, tol = 0)
  expect_manual_num_approx(res_r0, "KEEP_Y1", 99, tol = 0)
  expect_manual_num_approx(res_r0, "RC_R0_DUP", 459, tol = 0)
  expect_manual_num_approx(res_r0, "KEEP_Y2", 88, tol = 0)

  # Low 2: estimates store / restore preserves mi_est_cache for replay
  res_er <- run_manual_example(c(
    "drop _all",
    "set obs 30",
    "set seed 23",
    "gen x = rnormal()",
    "gen z = rnormal()",
    "gen y = 1 + x + 0.5 * z + rnormal()",
    "replace x = . in 1/4",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y z, add(3) rseed(23)",
    "mi estimate: regress y x",
    "estimates store m1",
    "regress y z",
    "estimates restore m1",
    "capture mi estimate",
    "display \"RC_EST_REPLAY=\" _rc"
  ))
  expect_equal(res_er$status, 0L, info = res_er$output)
  expect_manual_num_approx(res_er, "RC_EST_REPLAY", 0, tol = 0)

  # Low 3: intreg stats exclude hard missing .a from Complete and report accurate Imputed under force
  res_is <- run_manual_example(c(
    "drop _all",
    "input ll ul x",
    "1 1 1",
    "2 2 2",
    "3 3 3",
    "4 4 4",
    "5 5 5",
    ".a .a 6",
    "1 3 7",
    ". . .",
    "end",
    "mi set wide",
    "mi impute intreg ynew x, ll(ll) ul(ul) add(2) force rseed(12)",
    "matrix NC = r(N_complete)",
    "matrix NINC = r(N_incomplete)",
    "matrix NIMP = r(N_imputed)",
    "display \"IR_NC=\" NC[1,1]",
    "display \"IR_NINC=\" NINC[1,1]",
    "display \"IR_NIMP=\" NIMP[1,1]"
  ))
  expect_equal(res_is$status, 0L, info = res_is$output)
  expect_equal(manual_num(res_is, "IR_NC"), 5, tolerance = 0)
  expect_equal(manual_num(res_is, "IR_NINC"), 2, tolerance = 0)
  expect_equal(manual_num(res_is, "IR_NIMP"), 1, tolerance = 0)

  # Low 4: esample() guards in mi predict and mi predictnl
  res_esg <- run_manual_example(c(
    "drop _all",
    "set obs 20",
    "set seed 61",
    "gen x = rnormal()",
    "gen y = 1 + x + rnormal()",
    "replace x = . in 1/3",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y, add(2) rseed(61)",
    "mi estimate, saving(esg_s, replace): regress y x",
    "capture mi predict p1 using esg_s, esample(x)",
    "display \"RC_P_IMP=\" _rc",
    "capture mi predictnl p2 = predict(xb) using esg_s, esample(x)",
    "display \"RC_NL_IMP=\" _rc",
    "mi convert mlong, clear",
    "gen es_ok = 1",
    "capture mi predict p3 using esg_s, esample(es_ok)",
    "display \"RC_P_MLONG=\" _rc",
    "capture mi predictnl p4 = predict(xb) using esg_s, esample(es_ok)",
    "display \"RC_NL_MLONG=\" _rc"
  ))
  expect_equal(res_esg$status, 0L, info = res_esg$output)
  expect_manual_num_approx(res_esg, "RC_P_IMP", 198, tol = 0)
  expect_manual_num_approx(res_esg, "RC_NL_IMP", 198, tol = 0)
  expect_manual_num_approx(res_esg, "RC_P_MLONG", 198, tol = 0)
  expect_manual_num_approx(res_esg, "RC_NL_MLONG", 198, tol = 0)
})

test_that("Sixth audit edge cases: predictnl mixed nooffset remap, wide mi xeq drop/sort, and mi test i.var", {
  # 1. mi predictnl with mixed predict(xb) - predict(xb, nooffset) and "nooffset" varname after column reorder
  res_off <- run_manual_example(c(
    "drop _all",
    "set obs 40",
    "set seed 77",
    "gen off = 0.25 * _n / 40",
    "gen x = rnormal()",
    "gen y = rpoisson(exp(0.5 + 0.4 * x + off))",
    "replace x = . in 1/4",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y off, add(3) rseed(77)",
    "mi estimate, saving(off_s, replace): poisson y x, offset(off)",
    "mi convert wide, clear",
    "order y x off",
    "mi predictnl diff_off = predict(xb) - predict(xb, nooffset) using off_s",
    "gen err_off = abs(diff_off - off)",
    "summarize err_off",
    "display \"MAX_OFF_ERR=\" %12.8f r(max)",
    "drop off",
    "mi predictnl xb_no = predict(xb, nooffset) using off_s",
    "capture mi predictnl xb_with = predict(xb) using off_s",
    "display \"RC_DROPPED_OFF=\" _rc"
  ))
  expect_equal(res_off$status, 0L, info = res_off$output)
  expect_manual_num_approx(res_off, "MAX_OFF_ERR", 0, tol = 1e-6)
  expect_manual_num_approx(res_off, "RC_DROPPED_OFF", 111, tol = 0)

  # 2. mi xeq wide: subsetting (m=0 drop if) preserves _1_*.._M_*; sorting (mi xeq: sort ivar) aligns by row identity
  res_xeq <- run_manual_example(c(
    "drop _all",
    "input id x",
    "1 30",
    "2 .",
    "3 10",
    "4 40",
    "end",
    "mi set wide",
    "mi register imputed x",
    "mi set M = 2",
    "replace _1_x = 5 in 2",
    "replace _2_x = 15 in 2",
    "mi xeq 0: drop if id == 4",
    "display \"DROP_N=\" _N",
    "display \"DROP_1_ID2=\" _1_x[2]",
    "display \"DROP_2_ID3=\" _2_x[3]",
    "mi xeq: sort x",
    "save \"wide_sorted.dta\", replace"
  ))
  expect_equal(res_xeq$status, 0L, info = res_xeq$output)
  expect_manual_num_approx(res_xeq, "DROP_N", 3, tol = 0)
  expect_manual_num_approx(res_xeq, "DROP_1_ID2", 5, tol = 0)
  expect_manual_num_approx(res_xeq, "DROP_2_ID3", 10, tol = 0)
  ws <- haven::read_dta(file.path(res_xeq$workdir, "wide_sorted.dta"))
  # Sorted by m=0 x: id=3 (x=10), id=1 (x=30), id=2 (x=.)
  expect_equal(as.numeric(ws$id), c(3, 1, 2))
  expect_equal(as.numeric(ws$`_1_x`), c(10, 30, 5))
  expect_equal(as.numeric(ws$`_2_x`), c(10, 30, 15))

  # 3. mi test i.<varname> factor-varlist shorthand
  res_fac <- run_manual_example(c(
    "drop _all",
    "set obs 45",
    "set seed 91",
    "gen grp = mod(_n - 1, 3) + 1",
    "gen x = rnormal()",
    "gen y = 1 + 0.8 * (grp == 2) - 0.5 * (grp == 3) + 0.6 * x + rnormal()",
    "replace x = . in 1/5",
    "mi set flong",
    "mi register imputed x",
    "mi impute regress x y i.grp, add(3) rseed(91)",
    "mi estimate: regress y i.grp x",
    "mi test i.grp",
    "display \"FAC_DF=\" r(df)",
    "display \"FAC_DROP=\" r(drop)",
    "display \"FAC_F=\" %10.6f r(F)",
    "mi test 2.grp 3.grp",
    "display \"EXP_F=\" %10.6f r(F)"
  ))
  expect_equal(res_fac$status, 0L, info = res_fac$output)
  expect_manual_num_approx(res_fac, "FAC_DF", 2, tol = 0)
  expect_manual_num_approx(res_fac, "FAC_DROP", 0, tol = 0)
  expect_equal(manual_num(res_fac, "FAC_F"), manual_num(res_fac, "EXP_F"), tolerance = 1e-6)
})
