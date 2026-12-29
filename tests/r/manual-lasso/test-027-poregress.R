# Manual entry: [LASSO] poregress — Partialing-out lasso linear regression
# URL: https://www.stata.com/manuals/lassoporegress.pdf

test_that("poregress: POLR & semi SPOLR, vce(robust|cluster), sqrtlasso, reestimate, stored e()", {
  code <- '
use breathe.dta, clear
do no2
poregress react no2_class, controls($cc i.($fc))
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "KSEL=" e(k_controls_sel)
display "KVOI=" e(k_varsofinterest)
display "VCE=" e(vce)
display "DF=" e(df)
display "B=" %12.7f _b[no2_class]
display "SE=" %12.7f _se[no2_class]

poregress react no2_class, controls($cc i.($fc)) semi
display "SEMI_B=" %12.7f _b[no2_class]
display "SEMI_SE=" %12.7f _se[no2_class]

poregress react no2_class, controls($cc i.($fc)) vce(cluster grade)
display "CL_NCL=" e(N_clust)
display "CL_SE=" %12.7f _se[no2_class]

poregress react no2_class, controls($cc i.($fc)) sqrtlasso
display "SQ_B=" %12.7f _b[no2_class]

poregress react no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
display "CV_B=" %12.7f _b[no2_class]
lassoselect id = 5, for(react)
poregress, reestimate
display "RE_B=" %12.7f _b[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "poregress")
  expect_equal(manual_tag(res, "MODEL"), "linear")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_num(res, "KVOI"), 1)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_equal(manual_num(res, "DF"), 1)
  expect_true(manual_num(res, "B") > 1.5 && manual_num(res, "B") < 3.5)
  expect_gt(manual_num(res, "SE"), 0)
  expect_true(manual_num(res, "SEMI_B") > 1.5 && manual_num(res, "SEMI_B") < 3.5)
  expect_gt(manual_num(res, "SEMI_SE"), 0)
  expect_gt(manual_num(res, "CL_NCL"), 1)
  expect_gt(manual_num(res, "CL_SE"), 0)
  expect_true(is.finite(manual_num(res, "SQ_B")))
  expect_true(is.finite(manual_num(res, "RE_B")))
})

test_that("poregress: agrees with R Frisch-Waugh-Lovell partialing-out GMM oracle", {
  set.seed(606)
  n <- 250
  cl <- rep(1:25, each = 10)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  d <- 1.2 * x1 - 0.9 * x2 + rnorm(n, sd = 0.8)
  y <- 3.0 + 1.8 * d + 2.2 * x1 - 1.7 * x2 + rnorm(n, sd = 0.6)
  df <- data.frame(y = y, d = d, x1 = x1, x2 = x2, cl = cl)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  yt <- stats::resid(stats::lm(y ~ x1 + x2, data = df))
  dt <- stats::resid(stats::lm(d ~ x1 + x2, data = df))
  b_fwl <- sum(dt * yt) / sum(dt^2)
  res_fwl <- yt - b_fwl * dt
  # GMM sandwich variance on orthogonal score dt * (yt - b * dt)
  se_rob <- sqrt(sum((dt * res_fwl)^2) / (sum(dt^2)^2))
  s_cl <- rowsum(dt * res_fwl, as.factor(cl))
  se_cl <- sqrt(sum(s_cl^2) / (sum(dt^2)^2))

  code <- sprintf('
use "%s", clear
poregress y d, controls(x1 x2)
display "KSEL=" e(k_controls_sel)
display "B=" %%12.8f _b[d]
display "SE_ROB=" %%12.8f _se[d]
poregress y d, controls(x1 x2) vce(cluster cl)
display "SE_CL=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "KSEL"), 2)
  expect_manual_num_approx(res, "B", b_fwl, tol = 1e-5)
  expect_manual_num_approx(res, "SE_ROB", se_rob, tol = 1e-3)
  expect_manual_num_approx(res, "SE_CL", se_cl, tol = 5e-3)
})
