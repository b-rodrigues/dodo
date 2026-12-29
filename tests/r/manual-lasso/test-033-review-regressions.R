# Regression tests covering all PR review findings on the Stata 19 [LASSO] implementation.

test_that("review: VOI alignment with c.x##i.g, ib2.g, ranges, and poivregress matches R oracles", {
  set.seed(1101)
  n <- 240
  g <- sample(1:3, n, replace = TRUE)
  x <- rnorm(n)
  z <- rnorm(n)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  c1 <- rnorm(n)
  c2 <- rnorm(n)
  z1 <- rnorm(n)
  d <- 0.9 * z1 + 0.6 * c1 - 0.5 * c2 + rnorm(n, sd = 0.7)
  y <- 1.0 + 1.4 * x + 0.8 * (g == 2) - 1.2 * (g == 3) +
    0.9 * x * (g == 2) - 0.7 * x * (g == 3) + 0.6 * z +
    1.5 * x1 - 1.1 * x2 + 1.8 * c1 - 1.4 * c2 + rnorm(n, sd = 0.4)
  y_iv <- 0.5 + 1.3 * x1 - 0.9 * x2 + 1.6 * d + 1.9 * c1 - 1.5 * c2 + rnorm(n, sd = 0.4)

  df <- data.frame(y = y, y_iv = y_iv, g = g, x = x, z = z, x1 = x1, x2 = x2, c1 = c1, c2 = c2, d = d, z1 = z1)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  # R oracle 1: dsregress y c.x##i.g z, controls(c1 c2)
  fit_int <- stats::lm(y ~ x + factor(g) + x:factor(g) + z + c1 + c2, data = df)
  cf_int <- stats::coef(fit_int)

  # R oracle 2: dsregress y ib2.g x1-x2, controls(c1 c2)
  df$g2 <- stats::relevel(factor(df$g), ref = "2")
  fit_ib2 <- stats::lm(y ~ g2 + x1 + x2 + c1 + c2, data = df)
  cf_ib2 <- stats::coef(fit_ib2)

  # R oracle 3: poivregress y_iv x1-x2 (d = z1), controls(c1 c2) (just-identified 2SLS)
  X_iv <- cbind(1, df$x1, df$x2, df$d, df$c1, df$c2)
  Z_iv <- cbind(1, df$x1, df$x2, df$z1, df$c1, df$c2)
  b_iv <- solve(crossprod(Z_iv, X_iv), crossprod(Z_iv, df$y_iv))

  code <- sprintf('
use "%s", clear
dsregress y c.x##i.g z, controls(c1 c2)
display "I_KSEL=" e(k_controls_sel)
matrix EB = e(b)
display "I_X=" %%12.8f EB[1,1]
display "I_G2=" %%12.8f EB[1,2]
display "I_G3=" %%12.8f EB[1,3]
display "I_XG2=" %%12.8f EB[1,4]
display "I_XG3=" %%12.8f EB[1,5]
display "I_Z=" %%12.8f EB[1,6]
matrix TI = r(table)
display "TI_COLS=" colsof(TI)
local ti_cn : colnames TI
forvalues j = 1/8 {
  local ti_c : word `j\' of `ti_cn\'
  display "TI_C`j\'=`ti_c\'"
}
display "TI_V_Z=" %%12.8f TI[1,8]

dsregress y ib2.g x1-x2, controls(c1 c2)
matrix T2 = r(table)
local t2_cn : colnames T2
forvalues j = 1/5 {
  local t2_c : word `j\' of `t2_cn\'
  display "B2_C`j\'=`t2_c\'"
}
display "B2_G1=" %%12.8f T2[1,1]
display "B2_G2=" %%12.8f T2[1,2]
display "B2_G3=" %%12.8f T2[1,3]
display "B2_X1=" %%12.8f T2[1,4]
display "B2_X2=" %%12.8f T2[1,5]

poivregress y_iv x1-x2 (d = z1), controls((c1 c2))
display "IV_EXOG=" e(exog)
display "IV_X1=" %%12.8f _b[x1]
display "IV_X2=" %%12.8f _b[x2]
display "IV_D=" %%12.8f _b[d]
matrix TV = r(table)
local tv_cn : colnames TV
forvalues j = 1/3 {
  local tv_c : word `j\' of `tv_cn\'
  display "TV_C`j\'=`tv_c\'"
}
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "I_KSEL"), 2)
  expect_manual_num_approx(res, "I_X", unname(cf_int["x"]), tol = 1e-5)
  expect_manual_num_approx(res, "I_G2", unname(cf_int["factor(g)2"]), tol = 1e-5)
  expect_manual_num_approx(res, "I_G3", unname(cf_int["factor(g)3"]), tol = 1e-5)
  expect_manual_num_approx(res, "I_XG2", unname(cf_int["x:factor(g)2"]), tol = 1e-5)
  expect_manual_num_approx(res, "I_XG3", unname(cf_int["x:factor(g)3"]), tol = 1e-5)
  expect_manual_num_approx(res, "I_Z", unname(cf_int["z"]), tol = 1e-5)
  expect_equal(manual_num(res, "TI_COLS"), 8)
  expect_equal(manual_tag(res, "TI_C1"), "x")
  expect_equal(manual_tag(res, "TI_C2"), "1b.g")
  expect_equal(manual_tag(res, "TI_C3"), "2.g")
  expect_equal(manual_tag(res, "TI_C4"), "3.g")
  expect_equal(manual_tag(res, "TI_C5"), "1b.g#c.x")
  expect_equal(manual_tag(res, "TI_C6"), "2.g#c.x")
  expect_equal(manual_tag(res, "TI_C7"), "3.g#c.x")
  expect_equal(manual_tag(res, "TI_C8"), "z")
  expect_manual_num_approx(res, "TI_V_Z", unname(cf_int["z"]), tol = 1e-5)

  expect_equal(manual_tag(res, "B2_C1"), "1.g")
  expect_equal(manual_tag(res, "B2_C2"), "2b.g")
  expect_equal(manual_tag(res, "B2_C3"), "3.g")
  expect_equal(manual_tag(res, "B2_C4"), "x1")
  expect_equal(manual_tag(res, "B2_C5"), "x2")
  expect_manual_num_approx(res, "B2_G1", unname(cf_ib2["g21"]), tol = 1e-5)
  expect_equal(manual_num(res, "B2_G2"), 0)
  expect_manual_num_approx(res, "B2_G3", unname(cf_ib2["g23"]), tol = 1e-5)
  expect_manual_num_approx(res, "B2_X1", unname(cf_ib2["x1"]), tol = 1e-5)
  expect_manual_num_approx(res, "B2_X2", unname(cf_ib2["x2"]), tol = 1e-5)

  expect_equal(manual_tag(res, "IV_EXOG"), "x1 x2")
  expect_equal(manual_tag(res, "TV_C1"), "x1")
  expect_equal(manual_tag(res, "TV_C2"), "x2")
  expect_equal(manual_tag(res, "TV_C3"), "d")
  expect_manual_num_approx(res, "IV_X1", unname(b_iv[2]), tol = 1e-5)
  expect_manual_num_approx(res, "IV_X2", unname(b_iv[3]), tol = 1e-5)
  expect_manual_num_approx(res, "IV_D", unname(b_iv[4]), tol = 1e-5)
})

test_that("review: plugin eager postselection, e() matrices/macros, and out-of-sample predict/lassogof", {
  set.seed(1102)
  n <- 200
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  y <- 2.5 + 3.0 * x1 - 2.0 * x2 + rnorm(n, sd = 0.5)
  df <- data.frame(y = y, x1 = x1, x2 = x2, x3 = x3)
  df_small <- df[1:15, ]

  dta_train <- tempfile(fileext = ".dta")
  dta_test <- tempfile(fileext = ".dta")
  on.exit(unlink(c(dta_train, dta_test)), add = TRUE)
  haven::write_dta(df, dta_train)
  haven::write_dta(df_small, dta_test)

  ols <- stats::lm(y ~ x1 + x2, data = df)
  b_ols <- stats::coef(ols)
  pred_test <- stats::predict(ols, newdata = df_small)
  mse_test <- mean((df_small$y - pred_test)^2)

  code <- sprintf('
use "%s", clear
lasso linear y x1 x2 x3, selection(plugin)
display "SEL=" e(lasso_selection)
display "CRIT=" e(sel_criterion)
display "NLAM=" e(n_lambda)
display "STOP=" e(stop)
display "TITLE=" e(title)
display "MNO=" e(marginsnotok)
display "OTHER=" e(othervars_sel)
display "POSTV=" e(post_sel_vars)
display "L1MAX=" e(L1_max)
display "L2MAX=" e(L2_max)
display "DRMAX=" e(devratio_max)
matrix BS = e(b_standardized)
matrix BP = e(b_postselection)
display "BS_COLS=" colsof(BS)
display "BP_X1=" %%12.8f BP[1,1]
display "BP_X2=" %%12.8f BP[1,2]
display "BP_CONS=" %%12.8f BP[1,4]
display "PEN_X1=" %%12.8f _b[x1]

lassocoef, display(coef, postselection format(%%8.4f))
display "LC_NAMES=" r(names)
matrix LC = r(coef)
display "LC_X1=" %%12.8f LC[1,1]
display "LC_X2=" %%12.8f LC[2,1]
display "LC_CONS=" %%12.8f LC[3,1]

estimates save m_plug, replace
use "%s", clear
estimates clear
estimates use m_plug
predict double yp, postselection
display "YP1=" %%12.8f yp[1]
lassogof, postselection
matrix G = r(table)
display "G_MSE=" %%12.8f G[1,1]
display "G_OBS=" G[1,3]

* Out-of-sample guard when postselection was never computed (lassoselect without refit)
use "%s", clear
lasso linear y x1 x2 x3, selection(cv) rseed(12345)
estimates save m_cv, replace
use "%s", clear
estimates clear
estimates use m_cv
lassogof, postselection
', dta_train, dta_test, dta_train, dta_test)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "SEL"), "plugin")
  expect_equal(manual_tag(res, "CRIT"), "plugin")
  expect_equal(manual_num(res, "NLAM"), 1)
  expect_equal(manual_tag(res, "MNO"), "_ALL")
  expect_equal(manual_tag(res, "OTHER"), "x1 x2")
  expect_equal(manual_tag(res, "POSTV"), "x1 x2")
  expect_gt(manual_num(res, "BS_COLS"), 0)
  expect_gt(manual_num(res, "L1MAX"), 0)
  expect_gt(manual_num(res, "L2MAX"), 0)
  expect_gt(manual_num(res, "DRMAX"), 0.5)
  expect_equal(manual_tag(res, "LC_NAMES"), "active")

  # Postselection must equal exact OLS refit and differ strictly from penalized shrinkage.
  expect_manual_num_approx(res, "BP_X1", unname(b_ols["x1"]), tol = 1e-5)
  expect_manual_num_approx(res, "BP_X2", unname(b_ols["x2"]), tol = 1e-5)
  expect_manual_num_approx(res, "BP_CONS", unname(b_ols["(Intercept)"]), tol = 1e-5)
  expect_manual_num_approx(res, "LC_X1", unname(b_ols["x1"]), tol = 1e-5)
  expect_manual_num_approx(res, "LC_X2", unname(b_ols["x2"]), tol = 1e-5)
  expect_manual_num_approx(res, "LC_CONS", unname(b_ols["(Intercept)"]), tol = 1e-5)
  expect_gt(abs(manual_num(res, "LC_X1") - manual_num(res, "PEN_X1")), 0.01)

  # Out-of-sample predict & lassogof on smaller test dataset must match exact R predictions.
  expect_manual_num_approx(res, "YP1", unname(pred_test[1]), tol = 1e-5)
  expect_manual_num_approx(res, "G_MSE", mse_test, tol = 1e-5)
  expect_equal(manual_num(res, "G_OBS"), 15)
})

test_that("review: per-variable lasso() overrides on factor VOIs, pred(), and invalid var error", {
  set.seed(1103)
  n <- 160
  q41 <- sample(1:2, n, replace = TRUE)
  c1 <- rnorm(n)
  c2 <- rnorm(n)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  d <- 0.8 * z1 + 0.5 * c1 + rnorm(n)
  y <- 1.0 + 1.2 * (q41 == 2) + 1.0 * d + 1.3 * c1 - 0.8 * c2 + rnorm(n, sd = 0.6)
  df <- data.frame(y = y, q41 = q41, c1 = c1, c2 = c2, d = d, z1 = z1, z2 = z2)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  code <- sprintf('
use "%s", clear
dsregress y i.q41, controls(c1 c2) lasso(2bn.q41, selection(cv) rseed(12345))
lassoinfo
display "DS_OK=1"

poivregress y (d = z1 z2), controls(c1 c2) lasso(pred(d), selection(cv) rseed(12345)) lasso(d, selection(bic))
lassoinfo
display "IV_OK=1"

capture dsregress y q41, controls(c1 c2) lasso(nonexistent, selection(cv))
display "RC_BAD=" _rc
capture dsregress y q41
display "RC_NOCTRL=" _rc
capture poregress y q41, controls()
display "RC_EMPTYCTRL=" _rc
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "DS_OK"), 1)
  expect_manual_output_match(res, "2bn\\.q41\\s+linear\\s+cv")
  expect_equal(manual_num(res, "IV_OK"), 1)
  expect_manual_output_match(res, "\\bd\\s+linear\\s+bic")
  expect_manual_output_match(res, "pred\\(d\\)\\s+linear\\s+cv")
  expect_equal(manual_num(res, "RC_BAD"), 111)
  expect_equal(manual_num(res, "RC_NOCTRL"), 198)
  expect_equal(manual_num(res, "RC_EMPTYCTRL"), 198)
})

test_that("review: sqrtlasso cluster N_clust, fweight/iweight, lassogof offset/noconstant/noweights", {
  set.seed(1104)
  n <- 200
  G <- 20
  cl <- rep(1:G, each = n / G)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  fw <- sample(1:4, n, replace = TRUE)
  fw_bad <- fw + 0.5
  offv <- rnorm(n, mean = 0.2, sd = 0.3)
  y <- 1.5 + 2.0 * x1 - 1.5 * x2 + rnorm(n, sd = 0.6)
  y_noc <- 2.0 * x1 - 1.5 * x2 + rnorm(n, sd = 0.6)
  yp <- rpois(n, exp(0.2 + offv + 0.6 * x1 - 0.5 * x2))
  df <- data.frame(y = y, y_noc = y_noc, yp = yp, x1 = x1, x2 = x2, cl = cl, fw = fw, fw_bad = fw_bad, offv = offv)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  lam_sq_cl <- lasso_plugin_lambda_sqrt(G, 2)
  lam_sq_n <- lasso_plugin_lambda_sqrt(n, 2)

  code <- sprintf('
use "%s", clear
sqrtlasso y x1 x2, selection(plugin) cluster(cl)
display "SQ_LCL=" %%12.7f e(lambda_sel)
display "SQ_NCL=" e(N_clust)

lasso linear y x1 x2 [fweight=fw], selection(plugin)
display "FW_N=" e(N)
lassogof
matrix GFW = r(table)
display "GFW_MSE=" %%12.8f GFW[1,1]
display "GFW_OBS=" GFW[1,3]
lassogof, noweights
matrix GNU = r(table)
display "GNU_MSE=" %%12.8f GNU[1,1]
display "GNU_OBS=" GNU[1,3]

capture lasso linear y x1 x2 [fweight=fw], selection(cv)
display "RC_FWCV=" _rc
capture lasso linear y x1 x2 [aweight=fw], selection(plugin)
display "RC_AW=" _rc
capture lasso linear y x1 x2 [pweight=fw], selection(plugin)
display "RC_PW=" _rc
capture lasso linear y x1 x2 [fweight=fw_bad], selection(plugin)
display "RC_FWBAD=" _rc

lasso linear y_noc x1 x2, noconstant selection(bic)
matrix BNOC = e(b)
display "NOC_X1=" %%12.8f BNOC[1,1]
display "NOC_X2=" %%12.8f BNOC[1,2]
lassogof
matrix GNOC = r(table)
display "GNOC_R2=" %%12.8f GNOC[1,2]

lasso poisson yp x1 x2, offset(offv) selection(bic)
matrix BPO = e(b)
display "PO_X1=" %%12.8f BPO[1,1]
display "PO_X2=" %%12.8f BPO[1,2]
display "PO_C=" %%12.8f BPO[1,3]
lassogof
matrix GPO = r(table)
display "GPO_DEV=" %%12.8f GPO[1,1]
display "GPO_DR=" %%12.8f GPO[1,2]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "SQ_NCL"), G)
  expect_manual_num_approx(res, "SQ_LCL", lam_sq_cl, tol = 1e-4)
  expect_gt(abs(manual_num(res, "SQ_LCL") - lam_sq_n), 5.0)

  expect_equal(manual_num(res, "FW_N"), sum(fw))
  expect_equal(manual_num(res, "GFW_OBS"), sum(fw))
  expect_equal(manual_num(res, "GNU_OBS"), n)
  expect_gt(abs(manual_num(res, "GFW_MSE") - manual_num(res, "GNU_MSE")), 1e-4)

  expect_equal(manual_num(res, "RC_FWCV"), 101)
  expect_equal(manual_num(res, "RC_AW"), 101)
  expect_equal(manual_num(res, "RC_PW"), 101)
  expect_equal(manual_num(res, "RC_FWBAD"), 401)

  # Uncentered null deviance for noconstant linear model
  eta_noc <- manual_num(res, "NOC_X1") * x1 + manual_num(res, "NOC_X2") * x2
  r2_noc_r <- 1 - mean((y_noc - eta_noc)^2) / mean(y_noc^2)
  expect_manual_num_approx(res, "GNOC_R2", r2_noc_r, tol = 1e-4)

  # Poisson deviance ratio with offset(offv)
  eta_po <- offv + manual_num(res, "PO_C") + manual_num(res, "PO_X1") * x1 + manual_num(res, "PO_X2") * x2
  mu_po <- exp(eta_po)
  mu0_po <- exp(offv + log(sum(yp) / sum(exp(offv))))
  p_dev <- function(y, mu) mean(2 * (ifelse(y > 0, y * log(y / mu), 0) - (y - mu)))
  dr_po_r <- 1 - p_dev(yp, mu_po) / p_dev(yp, mu0_po)
  expect_manual_num_approx(res, "GPO_DEV", p_dev(yp, mu_po), tol = 1e-4)
  expect_manual_num_approx(res, "GPO_DR", dr_po_r, tol = 1e-4)
})

test_that("review: G/(G-1) finite-cluster scaling in poregress and pologit vce(cluster)", {
  set.seed(1105)
  n <- 160
  G <- 4
  cl <- rep(1:G, each = n / G)
  x1 <- rnorm(n)
  d <- 0.9 * x1 + rnorm(n)
  y <- 1.0 + 1.5 * d + 2.0 * x1 + 0.6 * (cl - 2.5) + rnorm(n, sd = 0.5)
  yb <- rbinom(n, 1, plogis(-0.2 + 0.9 * d + 1.4 * x1 + 0.3 * (cl - 2.5)))
  df <- data.frame(y = y, yb = yb, d = d, x1 = x1, cl = cl)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  # Linear PO cluster GMM oracle with G/(G-1)
  ry <- stats::resid(stats::lm(y ~ x1, data = df))
  rd <- stats::resid(stats::lm(d ~ x1, data = df))
  b_po <- sum(rd * ry) / sum(rd^2)
  psi <- rd * (ry - b_po * rd)
  bread_po <- sum(rd^2)
  S_po <- rowsum(psi, cl)
  se_po_cl <- sqrt((G / (G - 1)) * sum(S_po^2) / bread_po^2)

  # Logit PO cluster GMM oracle with G/(G-1)
  fit_l <- stats::glm(yb ~ d + x1, family = stats::binomial(), data = df)
  p_l <- stats::fitted(fit_l)
  wp_l <- p_l * (1 - p_l)
  z_tilde <- stats::resid(stats::lm(d ~ x1, weights = wp_l, data = df))
  psi_l <- (yb - p_l) * z_tilde
  H_l <- sum(wp_l * d * z_tilde)
  S_l <- rowsum(psi_l, cl)
  se_l_cl <- sqrt((G / (G - 1)) * sum(S_l^2) / H_l^2)

  code <- sprintf('
use "%s", clear
poregress y d, controls(x1) vce(cluster cl)
display "PO_KSEL=" e(k_controls_sel)
display "PO_SE=" %%12.8f _se[d]
pologit yb d, controls(x1) vce(cluster cl)
display "PL_KSEL=" e(k_controls_sel)
display "PL_SE=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "PO_KSEL"), 1)
  expect_manual_num_approx(res, "PO_SE", se_po_cl, tol = 1e-5)
  expect_equal(manual_num(res, "PL_KSEL"), 1)
  expect_manual_num_approx(res, "PL_SE", se_l_cl, tol = 1e-4)
})

test_that("review: Cox basesurv updates on lassoselect and differs for postselection; invalid options rejected", {
  set.seed(1106)
  n <- 90
  X <- matrix(rnorm(n * 6), ncol = 6)
  eta <- 0.8 * X[, 1] - 0.7 * X[, 2] + 0.5 * X[, 3]
  t <- rexp(n, rate = exp(eta))
  died <- rbinom(n, 1, 0.85)
  df <- data.frame(t = t, died = died, x1 = X[, 1], x2 = X[, 2], x3 = X[, 3], x4 = X[, 4], x5 = X[, 5], x6 = X[, 6])
  df$yb <- as.integer(X[, 1] > 0)
  df$y <- X[, 1] + rnorm(n)
  df$w <- rep(1, n)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  code <- sprintf('
use "%s", clear
stset t, failure(died)
capture lasso cox x1-x6 [iweight=w]
display "RC_COXW=" _rc
capture lasso cox x1-x6, selection(plugin)
display "RC_COXPL=" _rc
capture lasso probit yb x1-x6, selection(plugin)
display "RC_PRPL=" _rc
capture elasticnet linear y x1-x6, selection(plugin)
display "RC_ENPL=" _rc
capture elasticnet linear y x1-x6, selection(adaptive)
display "RC_ENAD=" _rc
capture sqrtlasso y x1-x6, selection(adaptive)
display "RC_SQAD=" _rc

lasso cox x1-x6, selection(cv, alllambdas) rseed(12345)
lassoselect id = 10
predict double s_pen1, basesurv penalized
predict double s_post1, basesurv postselection
lassoselect id = 35
predict double s_pen2, basesurv penalized
gen double d_sel = abs(s_pen1 - s_pen2)
gen double d_post = abs(s_pen1 - s_post1)
summarize d_sel, meanonly
display "DIFF_SEL=" %%12.8f r(max)
summarize d_post, meanonly
display "DIFF_POST=" %%12.8f r(max)
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "RC_COXW"), 101)
  expect_equal(manual_num(res, "RC_COXPL"), 198)
  expect_equal(manual_num(res, "RC_PRPL"), 198)
  expect_equal(manual_num(res, "RC_ENPL"), 198)
  expect_equal(manual_num(res, "RC_ENAD"), 198)
  expect_equal(manual_num(res, "RC_SQAD"), 198)
  expect_gt(manual_num(res, "DIFF_SEL"), 1e-4)
  expect_gt(manual_num(res, "DIFF_POST"), 1e-4)
})

test_that("review: contrast ar.g uses actual factor levels, penaltywt, crossgrid(union), coefpath data, adaptive single step, xpo lassoselect/reestimate, vl dummy", {
  set.seed(1107)
  n <- 180
  g0 <- sample(c(0, 1, 2), n, replace = TRUE)
  g10 <- sample(c(10, 20, 30), n, replace = TRUE)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  x4 <- rnorm(n)
  d <- 0.8 * x1 + 0.5 * x2 + rnorm(n)
  y <- 1.0 + 1.5 * x1 - 1.2 * x2 + 0.6 * g0 + 0.05 * g10 + 0.9 * d + rnorm(n, sd = 0.5)
  df <- data.frame(y = y, d = d, g0 = g0, g10 = g10, x1 = x1, x2 = x2, x3 = x3, x4 = x4)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  code <- sprintf('
use "%s", clear
regress y i.g0
contrast ar.g0
matrix C0 = r(table)
local c0_cn : colnames C0
local c0_1 : word 1 of `c0_cn\'
local c0_2 : word 2 of `c0_cn\'
display "AR0_1=`c0_1\'"
display "AR0_2=`c0_2\'"

regress y i.g10
contrast ar.g10
matrix C10 = r(table)
local c10_cn : colnames C10
local c10_1 : word 1 of `c10_cn\'
local c10_2 : word 2 of `c10_cn\'
display "AR10_1=`c10_1\'"
display "AR10_2=`c10_2\'"

* penaltywt()
matrix pw = (0, 100, 1, 1)
lasso linear y x1 x2 x3 x4, selection(bic) penaltywt(pw)
matrix BPW = e(b)
display "PW_X1=" %%12.7f BPW[1,1]
display "PW_X2=" %%12.7f BPW[1,2]

* crossgrid(union)
elasticnet linear y x1 x2 x3 x4, alphas(1 0.5) crossgrid(union) selection(bic)
display "EN_CG=" e(crossgrid)

* coefpath, data() exports coefficient columns
lasso linear y x1 x2 x3 x4, selection(bic)
coefpath, data(cp_data, replace)

* lassoknots, alllambdas nolstretch
lassoknots
matrix K1 = r(table)
display "KN_ROWS=" rowsof(K1)
lassoknots, alllambdas nolstretch
matrix K2 = r(table)
display "KA_ROWS=" rowsof(K2)

* adaptive plots single step (monotonic xvar)
lasso linear y x1 x2 x3 x4, selection(adaptive) rseed(12345)
cvplot, data(ad_cv, replace)
coefpath, data(ad_cp, replace)

* xpo lassoselect requires xfold() and resample(), clears r(table), and reestimate reuses changes
xporegress y d, controls(x1 x2 x3 x4) xfolds(3) selection(cv) rseed(12345)
display "XP_B1=" %%12.8f _b[d]
capture lassoselect id = 2, for(y)
display "RC_XPMISS=" _rc
lassoknots, for(y) xfold(1)
lassoselect id = 2, for(y) xfold(1)
capture confirm matrix r(table)
display "RC_RTABLE=" _rc
xporegress, reestimate
display "XP_B2=" %%12.8f _b[d]

xporegress y d, controls(x1 x2 x3 x4) xfolds(3) resample(2) selection(cv) rseed(12345)
capture lassoselect id = 2, for(y) xfold(1)
display "RC_RESMISS=" _rc

* Stale $vldummy cleared when hydrating a dataset without vldummy
use fakesurvey_vl.dta, clear
vl rebuild
display "VL1=" "$vldummy"
use "%s", clear
char _dta[_vlsysnames] "vlcontinuous"
char x1[_vlsysname] "vlcontinuous"
char x2[_vlsysname] "vlcontinuous"
vl rebuild
display "VL2=" "$vldummy"
', dta_path, dta_path)
  res <- run_manual_example(code, data = "fakesurvey_vl")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "AR0_1"), "ar1vs0.g0")
  expect_equal(manual_tag(res, "AR0_2"), "ar2vs1.g0")
  expect_equal(manual_tag(res, "AR10_1"), "ar20vs10.g10")
  expect_equal(manual_tag(res, "AR10_2"), "ar30vs20.g10")

  expect_gt(abs(manual_num(res, "PW_X1")), 1.0)
  expect_equal(manual_num(res, "PW_X2"), 0)
  expect_equal(manual_tag(res, "EN_CG"), "union")
  expect_gt(manual_num(res, "KA_ROWS"), manual_num(res, "KN_ROWS"))

  cp_df <- haven::read_dta(file.path(res$workdir, "cp_data.dta"))
  expect_true(all(c("id", "lambda", "l1norm", "l1normraw", "xvar", "x1", "x2", "x3", "x4") %in% names(cp_df)))

  ad_cv_df <- haven::read_dta(file.path(res$workdir, "ad_cv.dta"))
  ad_cp_df <- haven::read_dta(file.path(res$workdir, "ad_cp.dta"))
  expect_true(all(diff(ad_cv_df$lambda) <= 1e-10) || all(diff(ad_cv_df$lambda) >= -1e-10))
  expect_true(all(diff(ad_cp_df$xvar) >= -1e-10) || all(diff(ad_cp_df$xvar) <= 1e-10))

  expect_equal(manual_num(res, "RC_XPMISS"), 198)
  expect_true(manual_num(res, "RC_RTABLE") != 0)
  expect_gt(abs(manual_num(res, "XP_B1") - manual_num(res, "XP_B2")), 1e-5)
  expect_equal(manual_num(res, "RC_RESMISS"), 198)

  expect_gt(nchar(manual_tag(res, "VL1")), 0)
  expect_equal(manual_tag(res, "VL2"), "")
})

test_that("review: lassocoef eform top-level option and ridge log scaling", {
  set.seed(1108)
  n <- 150
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  yb <- rbinom(n, 1, plogis(-0.1 + 1.2 * x1 - 0.9 * x2))
  y <- 1.0 + 1.5 * x1 - 1.1 * x2 + rnorm(n, sd = 0.5)
  df <- data.frame(y = y, yb = yb, x1 = x1, x2 = x2)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  code <- sprintf('
use "%s", clear
lasso logit yb x1 x2, selection(bic)
lassocoef, display(coef, postselection)
matrix LC_B = r(coef)
lassocoef, display(coef, postselection) eform
matrix LC_E = r(coef)
display "LC_B1=" %%12.8f LC_B[1,1]
display "LC_E1=" %%12.8f LC_E[1,1]
display "LC_RN=" r(names)

elasticnet linear y x1 x2, alphas(0) selection(bic, gridminok)
display "RG_GMAX=" %%12.7f e(lambda_gmax)
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "LC_E1", exp(manual_num(res, "LC_B1")), tol = 1e-5)
  expect_equal(manual_tag(res, "LC_RN"), "active")

  # Verify ridge Grid value 1 log line matches e(lambda_gmax) (no 1e5 multiplier bug)
  gmax <- manual_num(res, "RG_GMAX")
  g1_lines <- grep("Grid value 1:", res$lines, value = TRUE)
  g1_line <- g1_lines[length(g1_lines)]
  expect_true(length(g1_lines) >= 1L, info = res$output)
  g1_lam <- as.numeric(sub(".*lambda\\s*=\\s*([0-9.eE+-]+).*", "\\1", g1_line))
  expect_true(abs(g1_lam - gmax) / max(gmax, 1e-9) < 0.01,
              info = sprintf("Grid value 1 lambda (%g) != e(lambda_gmax) (%g)", g1_lam, gmax))
})
