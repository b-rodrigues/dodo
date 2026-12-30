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
    "capture mi estimate: regress y x1 x2",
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
    "mi impute logit hightar i.smokes attack age bmi, add(3) augment rseed(11)",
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
