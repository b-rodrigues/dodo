# Stata 19 Base Reference Manual — boxcox
# https://www.stata.com/manuals/rboxcox.pdf
#
# Examples 1–3 use the NHANES II extract nhanes2 (10,351 observations):
#   boxcox bpdiast bmi tcresult, notrans(age sex) model(theta) lrtest
#   boxcox bpdiast bmi tcresult age sex, model(lhsonly) lrtest nolog nologlr
#   boxcox bpdiast bmi tcresult, notrans(sex age) model(rhsonly) lrtest nolog nologlr

test_that("boxcox: manual examples 1-3 output and transformed estimates", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "boxcox bpdiast bmi tcresult, notrans(age sex) model(theta) lrtest",
      "boxcox bpdiast bmi tcresult age sex, model(lhsonly) lrtest nolog nologlr",
      "boxcox bpdiast bmi tcresult, notrans(sex age) model(rhsonly) lrtest nolog nologlr"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: theta model.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*10,351")
  expect_manual_output_match(res, "LR chi2\\(5\\)\\s*=\\s*2515\\.00")
  expect_manual_output_match(res, "Log likelihood =\\s*-39774\\.987")
  expect_manual_output_match(res, "/lambda\\s+\\.6383286\\s+\\.1577601\\s+4\\.05\\s+0\\.000\\s+\\.3291245\\s+\\.9475327")
  expect_manual_output_match(res, "/theta\\s+\\.1988197\\s+\\.0454088\\s+4\\.38\\s+0\\.000\\s+\\.1098201\\s+\\.2878193")
  expect_manual_output_match(res, "age\\s+\\.003811\\s+319\\.060\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "sex\\s+-?\\.?1054887\\s+243\\.284\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "bmi\\s+\\.0872041\\s+1369\\.235\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "tcresult\\s+\\.004734\\s+81\\.177\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "_cons\\s+5\\.835555")
  expect_manual_output_match(res, "/sigma\\s+\\.3348267")
  expect_manual_output_match(res, "theta=lambda = -1\\s+-40162\\.898\\s+775\\.82\\s+0\\.000")
  expect_manual_output_match(res, "theta=lambda = 0\\s+-39790\\.945\\s+31\\.92\\s+0\\.000")
  expect_manual_output_match(res, "theta=lambda = 1\\s+-39928\\.606\\s+307\\.24\\s+0\\.000")

  # Example 2: lhs-only model.
  expect_manual_output_match(res, "LR chi2\\(4\\)\\s*=\\s*2509\\.56")
  expect_manual_output_match(res, "Log likelihood =\\s*-39777\\.709")
  expect_manual_output_match(res, "/theta\\s+\\.2073268\\s+\\.0452895\\s+4\\.58\\s+0\\.000\\s+\\.1185611\\s+\\.2960926")
  expect_manual_output_match(res, "bmi\\s+\\.0272628\\s+1375\\.841\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "tcresult\\s+\\.0006929\\s+82\\.380\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "age\\s+\\.0040141\\s+334\\.117\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "sex\\s+-?\\.?1122274\\s+263\\.219\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "_cons\\s+6\\.302855")
  expect_manual_output_match(res, "/sigma\\s+\\.3476615")
  expect_manual_output_match(res, "theta = -1\\s+-40146\\.678\\s+737\\.94\\s+0\\.000")
  expect_manual_output_match(res, "theta = 0\\s+-39788\\.241\\s+21\\.06\\s+0\\.000")
  expect_manual_output_match(res, "theta = 1\\s+-39928\\.606\\s+301\\.79\\s+0\\.000")

  # Example 3: rhs-only model.
  expect_manual_output_match(res, "LR chi2\\(5\\)\\s*=\\s*2500\\.79")
  expect_manual_output_match(res, "Log likelihood =\\s*-39928\\.212")
  expect_manual_output_match(res, "/lambda\\s+\\.8658841\\s+\\.1522387\\s+5\\.69\\s+0\\.000\\s+\\.5675018\\s+1\\.164266")
  expect_manual_output_match(res, "sex\\s+-3\\.544042\\s+235\\.020\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "age\\s+\\.128809\\s+311\\.754\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "bmi\\s+1\\.418215\\s+1396\\.709\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "tcresult\\s+\\.0462964\\s+78\\.500\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "_cons\\s+50\\.01498")
  expect_manual_output_match(res, "/sigma\\s+11\\.4557")
  expect_manual_output_match(res, "lambda = -1\\s+-39989\\.331\\s+122\\.24\\s+0\\.000")
  expect_manual_output_match(res, "lambda = 0\\s+-39942\\.945\\s+29\\.47\\s+0\\.000")
  expect_manual_output_match(res, "lambda = 1\\s+-39928\\.606\\s+0\\.79\\s+0\\.375")
})

test_that("boxcox: R oracle reproduces manual examples 1-3", {
  d <- haven::read_dta(manual_data_path("nhanes2"))
  y <- as.numeric(d$bpdiast)
  bmi <- d$bmi
  tc <- d$tcresult
  age <- d$age
  sex <- as.numeric(d$sex)
  N <- length(y)
  bc <- function(v, l) if (abs(l) < 1e-10) log(v) else (v^l - 1) / l

  # Theta model: different transformations on lhs and rhs.
  nll_theta <- function(par) {
    lam <- par[1]
    th <- par[2]
    W <- cbind(1, bc(bmi, lam), bc(tc, lam), age, sex)
    yy <- bc(y, th)
    fit <- lm.fit(W, yy)
    s2 <- sum(fit$residuals^2) / N
    -(-N / 2 * (log(2 * pi) + 1 + log(s2)) + (th - 1) * sum(log(y)))
  }
  o1 <- optim(c(0.5, 0.2), nll_theta, method = "Nelder-Mead",
              control = list(reltol = 1e-12, maxit = 5000))
  expect_equal(o1$convergence, 0)
  expect_equal(o1$par, c(0.6383286, 0.1988197), tolerance = 1e-3)
  expect_equal(-o1$value, -39774.987, tolerance = 5e-2)
  W1 <- cbind(1, bc(bmi, o1$par[1]), bc(tc, o1$par[1]), age, sex)
  f1 <- lm.fit(W1, bc(y, o1$par[2]))
  coef1 <- unname(f1$coefficients)
  expect_equal(coef1, c(5.835555, 0.0872041, 0.004734, 0.003811, -0.1054887),
               tolerance = 5e-4)
  expect_equal(sqrt(sum(f1$residuals^2) / N), 0.3348267, tolerance = 5e-5)

  # Lhs-only model.
  nll_lhs <- function(th) {
    W <- cbind(1, bmi, tc, age, sex)
    fit <- lm.fit(W, bc(y, th))
    s2 <- sum(fit$residuals^2) / N
    -(-N / 2 * (log(2 * pi) + 1 + log(s2)) + (th - 1) * sum(log(y)))
  }
  o2 <- optim(0.2, nll_lhs, method = "Brent", lower = -3, upper = 3,
              control = list(reltol = 1e-12))
  expect_equal(o2$par, 0.2073268, tolerance = 2e-4)
  expect_equal(-o2$value, -39777.709, tolerance = 5e-2)

  # Rhs-only model.
  nll_rhs <- function(lam) {
    W <- cbind(1, bc(bmi, lam), bc(tc, lam), age, sex)
    fit <- lm.fit(W, y)
    s2 <- sum(fit$residuals^2) / N
    -(-N / 2 * (log(2 * pi) + 1 + log(s2)))
  }
  o3 <- optim(0.8, nll_rhs, method = "Brent", lower = -3, upper = 3,
              control = list(reltol = 1e-12))
  expect_equal(o3$par, 0.8658841, tolerance = 2e-4)
  expect_equal(-o3$value, -39928.212, tolerance = 5e-2)
})
