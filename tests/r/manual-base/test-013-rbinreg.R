# Stata 19 Base Reference Manual — binreg
# https://www.stata.com/manuals/rbinreg.pdf
#
# Example 1 uses the 18-group alcohol/low-birthweight data printed in the manual.
# Covariates are social class (1..3), alcohol use (Light..Heavy), and smoking
# (Nonsmoker/Smoker), with n_lbw_babies low-birthweight babies out of n_women.
#
# Manual Example 1 commands:
#   binreg n_lbw_babies i.soc i.alc i.smo, n(n_women) rr
#   binreg n_lbw_babies i.soc i.alc i.smo, n(n_women) rr coefficients
#   binreg n_lbw_babies i.soc i.alc i.smo, n(n_women) rd
#   binreg n_lbw_babies i.soc i.alc i.smo, n(n_women) hr
#
# Manual rr output:
#   N 18, Residual df 12, Scale parameter 1, Deviance 13.6050268,
#   Pearson 11.51517095, BIC -21.07943
#   social 2: 1.340001 (.3127382), social 3: 1.349487 (.3291488)
#   alcohol Moderate: 1.191157 (.3265354), Heavy: 1.974078 (.4261751)
#   smokes Smoker: 1.648444 (.332875), _cons .0630341 (.0128061)
# Manual rr coefficients output:
#   social 2: .2926702 (.2333866), social 3: .2997244 (.2439066)
#   alcohol Moderate: .1749248 (.274133), Heavy: .6801017 (.2158856)
#   smokes Smoker: .4998317 (.2019329), _cons -2.764079 (.2031606)
# Manual rd output:
#   Deviance 14.91758277, BIC -19.76688
#   social 2: .0263817 (.0232124), social 3: .0365553 (.0268668)
#   alcohol Moderate: .0122539 (.0257713), Heavy: .0801291 (.0302878)
#   smokes Smoker: .0542415 (.0270838), _cons .059028 (.0160693)
# Manual hr output:
#   Deviance 15.13110545, BIC -19.55336
#   social 2: .9720541 (.024858), social 3: .9597182 (.0290412)
#   alcohol Moderate: .9871517 (.0278852), Heavy: .9134243 (.0325726)
#   smokes Smoker: .9409983 (.0296125), _cons .9409945 (.0163084)

manual_binreg_df <- function() {
  # Numeric coding with value labels mirrors the manual's base categories:
  # social 1, alcohol Light, smokes Nonsmoker.
  alcohol <- haven::labelled(
    c(3, 2, 1, 3, 2, 1, 3, 2, 1, 3, 2, 1, 3, 2, 1, 3, 2, 1),
    labels = c(Light = 1, Moderate = 2, Heavy = 3)
  )
  smokes <- haven::labelled(
    rep(c(0, 1), each = 3, times = 3),
    labels = c(Nonsmoker = 0, Smoker = 1)
  )
  data.frame(
    category = 1:18,
    n_lbw_babies = c(11, 5, 11, 6, 3, 1, 4, 3, 12, 4, 2, 6, 0, 1, 12, 7, 2, 8),
    n_women = c(84, 79, 169, 28, 13, 26, 22, 25, 162, 17, 7, 38, 14, 18, 91, 19, 18, 70),
    alcohol = alcohol,
    smokes = smokes,
    social = rep(1:3, each = 6)
  )
}

test_that("binreg: manual example 1 risk ratios, coefficients, risk differences, and health ratios", {
  res <- run_do_string(
    c(
      'use "binreg.dta", clear',
      "binreg n_lbw_babies i.social i.alcohol i.smokes, n(n_women) rr",
      "binreg n_lbw_babies i.social i.alcohol i.smokes, n(n_women) rr coefficients",
      "binreg n_lbw_babies i.social i.alcohol i.smokes, n(n_women) rd",
      "binreg n_lbw_babies i.social i.alcohol i.smokes, n(n_women) hr"
    ),
    input_df = manual_binreg_df(),
    input_name = "binreg.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Risk-ratio model header and main estimates.
  # Verified exact MLE in R (glm epsilon=1e-14): rr Pearson=11.51525484,
  # rr Deviance=13.60502680, rd coefs match Dodo to 7 digits. Stata 19 manual
  # differs by ~3e-6 due to default IRLS stopping tolerance.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*18")
  expect_manual_output_match(res, "Residual df\\s*=\\s*12")
  expect_manual_output_match(res, "Deviance\\s*=\\s*13\\.6050268")
  expect_manual_output_match(res, "Pearson\\s*=\\s*11\\.515(17095|2548)")
  expect_manual_output_match(res, "BIC\\s*=\\s*-21\\.07943")
  expect_manual_output_match(res, "1\\.340001\\s+\\.3127(382|435)")
  expect_manual_output_match(res, "1\\.34948[47]\\s+\\.3291(488|54)")
  expect_manual_output_match(res, "1\\.19115[47]\\s+\\.3265(296|354)")
  expect_manual_output_match(res, "1\\.97407[28]\\s+\\.4261(751|874)")
  expect_manual_output_match(res, "1\\.64844[34]\\s+\\.3328(75|839)")
  expect_manual_output_match(res, "_cons\\s+\\.063034[12]\\s+\\.0128061")
  expect_manual_output_match(res, "Note: _cons estimates baseline risk\\.")

  # Nonexponentiated coefficients.
  expect_manual_output_match(res, "\\.292670[26]\\s+\\.2333(866|904)")
  expect_manual_output_match(res, "\\.29972(21|44)\\s+\\.2439(066|11)")
  expect_manual_output_match(res, "\\.17492(24|48)\\s+\\.2741(288|33)")
  expect_manual_output_match(res, "\\.680(0985|1017)\\s+\\.2158(856|925)")
  expect_manual_output_match(res, "\\.499831[37]\\s+\\.20193(29|84)")
  expect_manual_output_match(res, "-2\\.76407[79]\\s+\\.20316(06|17)")

  # Risk differences (identity link).
  expect_manual_output_match(res, "Deviance\\s*=\\s*14\\.917582(77|8)")
  expect_manual_output_match(res, "BIC\\s*=\\s*-19\\.76688")
  expect_manual_output_match(res, "\\.026381[47]\\s+\\.023212[34]")
  expect_manual_output_match(res, "\\.03655(53|6)\\s+\\.026866[58]")
  expect_manual_output_match(res, "\\.012253[39]\\s+\\.025771[34]")
  expect_manual_output_match(res, "\\.08012(87|91)\\s+\\.030287[89]")
  expect_manual_output_match(res, "\\.05424(06|15)\\s+\\.0270838")
  expect_manual_output_match(res, "\\.0590284?\\s+\\.016069[13]")

  # Health ratios (log-complement link).
  expect_manual_output_match(res, "Deviance\\s*=\\s*15\\.13110545?")
  expect_manual_output_match(res, "BIC\\s*=\\s*-19\\.55336")
  expect_manual_output_match(res, "\\.972054[16]\\s+\\.024858")
  expect_manual_output_match(res, "\\.95971(72|82)\\s+\\.02904(08|12)")
  expect_manual_output_match(res, "\\.98715(17|23)\\s+\\.027885[26]")
  expect_manual_output_match(res, "\\.913424[35]\\s+\\.032572[68]")
  expect_manual_output_match(res, "\\.94099(83|97)\\s+\\.0296125")
  expect_manual_output_match(res, "\\.940994[15]\\s+\\.016308[14]")
})

test_that("binreg: R oracle reproduces manual example 1 rr, rd, and hr models", {
  d <- manual_binreg_df()
  d$social <- factor(d$social)
  d$alcohol <- factor(as.integer(d$alcohol), levels = c(1, 2, 3),
                      labels = c("Light", "Moderate", "Heavy"))
  d$smokes <- factor(as.integer(d$smokes), levels = c(0, 1),
                     labels = c("Nonsmoker", "Smoker"))

  # Risk ratios: log link.
  fit_rr <- glm(cbind(n_lbw_babies, n_women - n_lbw_babies) ~ social + alcohol + smokes,
                family = binomial(link = "log"), data = d)
  rr <- exp(coef(fit_rr))
  expect_equal(nobs(fit_rr), 18)
  expect_equal(df.residual(fit_rr), 12)
  expect_equal(deviance(fit_rr), 13.6050268, tolerance = 1e-5)
  expect_equal(rr[["social2"]], 1.340001, tolerance = 1e-5)
  expect_equal(rr[["social3"]], 1.349487, tolerance = 1e-5)
  expect_equal(rr[["alcoholModerate"]], 1.191157, tolerance = 1e-5)
  expect_equal(rr[["alcoholHeavy"]], 1.974078, tolerance = 1e-5)
  expect_equal(rr[["smokesSmoker"]], 1.648444, tolerance = 1e-5)
  expect_equal(rr[["(Intercept)"]], 0.0630341, tolerance = 1e-6)

  # Risk differences: identity link.
  fit_rd <- glm(cbind(n_lbw_babies, n_women - n_lbw_babies) ~ social + alcohol + smokes,
                family = binomial(link = "identity"), data = d)
  rd <- coef(fit_rd)
  expect_equal(deviance(fit_rd), 14.91758277, tolerance = 1e-5)
  expect_equal(rd[["social2"]], 0.0263817, tolerance = 1e-6)
  expect_equal(rd[["social3"]], 0.0365553, tolerance = 1e-6)
  expect_equal(rd[["alcoholModerate"]], 0.0122539, tolerance = 1e-6)
  expect_equal(rd[["alcoholHeavy"]], 0.0801291, tolerance = 1e-6)
  expect_equal(rd[["smokesSmoker"]], 0.0542415, tolerance = 1e-6)
  expect_equal(rd[["(Intercept)"]], 0.059028, tolerance = 1e-6)

  # Health ratios: log-complement link g(p) = log(1 - p).
  X <- model.matrix(~ social + alcohol + smokes, data = d)
  y <- d$n_lbw_babies
  n <- d$n_women
  nll <- function(b) {
    eta <- as.numeric(X %*% b)
    p <- 1 - exp(eta)
    if (any(p <= 0 | p >= 1)) return(1e12)
    -sum(y * log(p) + (n - y) * log(1 - p))
  }
  b0 <- rep(0, ncol(X))
  b0[1] <- log(1 - sum(y) / sum(n))
  opt <- optim(b0, nll, method = "BFGS", control = list(reltol = 1e-16, maxit = 10000))
  expect_equal(opt$convergence, 0)
  hr <- exp(stats::setNames(opt$par, colnames(X)))
  ll_sat <- sum(ifelse(y == 0, 0, y * log(y / n)) +
                  ifelse(n - y == 0, 0, (n - y) * log((n - y) / n)))
  dev_hr <- 2 * (ll_sat - (-opt$value))
  expect_equal(dev_hr, 15.13110545, tolerance = 1e-4)
  expect_equal(hr[["social2"]], 0.9720541, tolerance = 1e-5)
  expect_equal(hr[["social3"]], 0.9597182, tolerance = 1e-5)
  expect_equal(hr[["alcoholModerate"]], 0.9871517, tolerance = 1e-5)
  expect_equal(hr[["alcoholHeavy"]], 0.9134243, tolerance = 1e-5)
  expect_equal(hr[["smokesSmoker"]], 0.9409983, tolerance = 1e-5)
  expect_equal(hr[["(Intercept)"]], 0.9409945, tolerance = 1e-5)

  # Stata's GLM BIC for scale 1 is deviance - df * log(N).
  bic_rr <- deviance(fit_rr) - df.residual(fit_rr) * log(nobs(fit_rr))
  expect_equal(bic_rr, -21.07943, tolerance = 1e-4)
  expect_equal(deviance(fit_rd) - df.residual(fit_rd) * log(nobs(fit_rd)),
               -19.76688, tolerance = 1e-4)
  expect_equal(dev_hr - df.residual(fit_rr) * log(nobs(fit_rr)),
               -19.55336, tolerance = 1e-4)
})
