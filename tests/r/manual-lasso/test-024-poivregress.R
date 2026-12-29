# Manual entry: [LASSO] poivregress — Partialing-out lasso instrumental-variables regression
# URL: https://www.stata.com/manuals/lassopoivregress.pdf

test_that("poivregress: mroz2 manual example, stored e(), lassoinfo, reestimate, vce()", {
  code <- '
use mroz2.dta, clear
vl create vars = (kidslt6 kidsge6 age husage city exper)
vl substitute vars2 = c.vars c.vars#c.vars
vl create iv = (huseduc motheduc fatheduc)
vl substitute iv2 = c.iv c.iv#c.iv
poivregress lwage (educ = $iv2), controls($vars2) selection(cv) rseed(12345)
display "CMD=" e(cmd)
display "N=" e(N)
display "P=" e(k_controls)
display "Z=" e(k_inst)
display "KSEL_C=" e(k_controls_sel)
display "KSEL_Z=" e(k_inst_sel)
display "ENDO=" e(endog)
display "B=" %12.7f _b[educ]
display "SE=" %12.7f _se[educ]
lassoinfo

lassoselect id = 8, for(educ)
poivregress, reestimate
display "RE_B=" %12.7f _b[educ]

poivregress lwage (educ = $iv2), controls($vars2) selection(plugin)
display "PL_N=" e(N)
display "PL_B=" %12.7f _b[educ]

poivregress lwage (educ = $iv2), controls($vars2) vce(cluster city)
display "CL_NCL=" e(N_clust)
'
  res <- run_manual_example(code, data = "mroz2")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "poivregress")
  expect_equal(manual_num(res, "N"), 428)
  expect_equal(manual_num(res, "P"), 27)
  expect_equal(manual_num(res, "Z"), 9)
  expect_equal(manual_tag(res, "ENDO"), "educ")
  expect_manual_num_approx(res, "B", 0.0765154, tol = 0.03)
  expect_manual_num_approx(res, "SE", 0.0229707, tol = 0.015)
  expect_manual_output_match(res, "pred\\(educ\\)")
  expect_true(is.finite(manual_num(res, "RE_B")))
  expect_equal(manual_num(res, "PL_N"), 428)
  expect_equal(manual_num(res, "CL_NCL"), 2)
})

test_that("poivregress: agrees with R partialing-out GMM / 2SLS when controls & instruments are fixed", {
  set.seed(303)
  n <- 300
  x1 <- rnorm(n)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  u <- rnorm(n)
  d <- 0.8 * z1 + 0.5 * z2 + 0.7 * x1 + 0.6 * u + rnorm(n, sd = 0.5)
  y <- 1.0 + 1.2 * d + 1.5 * x1 + u
  df <- data.frame(y = y, d = d, x1 = x1, z1 = z1, z2 = z2)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  # Exact partialing-out IV (just-identified in predicted d_tilde)
  yt <- stats::resid(stats::lm(y ~ x1, data = df))
  dt <- stats::resid(stats::lm(d ~ x1, data = df))
  zt <- stats::resid(stats::lm(d ~ x1 + z1 + z2, data = df)) # fitted d minus E[d|x1]
  # Better: fitted value from OLS(d ~ x1 + z1 + z2) minus OLS(d ~ x1)
  d_hat_all <- stats::fitted(stats::lm(d ~ x1 + z1 + z2, data = df))
  d_hat_x <- stats::fitted(stats::lm(d ~ x1, data = df))
  w <- d_hat_all - d_hat_x
  b_iv <- sum(w * yt) / sum(w * dt)
  resid_iv <- yt - b_iv * dt
  se_iv <- sqrt(sum((w * resid_iv)^2) / (sum(w * dt)^2))

  code <- sprintf('
use "%s", clear
poivregress y (d = z1 z2), controls(x1)
display "B=" %%12.8f _b[d]
display "SE=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "B", b_iv, tol = 1e-4)
  expect_manual_num_approx(res, "SE", se_iv, tol = 1e-3)
})
