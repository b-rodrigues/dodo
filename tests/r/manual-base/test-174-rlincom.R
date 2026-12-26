# Stata 19 Base Reference Manual — lincom
# https://www.stata.com/manuals/rlincom.pdf
#
# Example 1 linear combinations after regress on regress.dta:
#   regress y x1 x2 x3
#   lincom x2 - x1
#   lincom 3*x1 + 500*x3
#   lincom x2/x1        (errors: not possible with test, r(131))
# Example 2 odds ratios after logit/logistic on lbw3.dta:
#   lincom 2.race + smoke, or
#   lincom smoke - 2.race, or
#   logistic low i.race ht ui ptd c.age##lwd smoke##lwd
#   lincom 1.smoke + 1.smoke#1.lwd
#   lincom 1.lwd + 30*1.lwd#c.age
# Example 3 multiple-equation lincom after mlogit on sysdsn1.dta:
#   lincom [Prepaid]male + [Prepaid]nonwhite
#   lincom [Prepaid]male + [Prepaid]nonwhite, rrr

test_that("lincom: manual example 1 linear combinations after regression", {
  res <- run_manual_example(
    c(
      'use "regress.dta", clear',
      "regress y x1 x2 x3",
      "lincom x2 - x1",
      "lincom 3*x1 + 500*x3",
      "lincom x2/x1"
    ),
    data = "regress"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "Number of obs\\s+=\\s+148")
  expect_manual_output_match(res, "x1\\s+1\\.457113\\s+1\\.07461")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6670")
  expect_manual_output_match(res, "\\( 1\\)\\s+- x1 \\+ x2 = 0")
  expect_manual_output_match(res, "\\.7645682\\s+\\.9950282\\s+0\\.77\\s+0\\.444\\s+-1\\.20218\\s+2\\.731316")
  expect_manual_output_match(res, "\\( 1\\)\\s+3\\*x1 \\+ 500\\*x3 = 0")
  expect_manual_output_match(res, "1\\.301825\\s+3\\.396624\\s+0\\.38\\s+0\\.702\\s+-5\\.411858\\s+8\\.015507")
  expect_manual_output_match(res, "not possible with test")
})

test_that("lincom: manual example 2 odds ratios after logit and logistic", {
  res <- run_manual_example(
    c(
      'use "lbw3.dta", clear',
      "logit low age lwd i.race smoke ptd ht ui",
      "lincom 2.race + smoke, or",
      "lincom smoke - 2.race, or",
      "logistic low i.race ht ui ptd c.age##lwd smoke##lwd",
      "lincom 1.smoke + 1.smoke#1.lwd",
      "lincom 1.lwd + 30*1.lwd#c.age"
    ),
    data = "lbw3"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "age\\s+-\\s*\\.0464796\\s+\\.0373888\\s+-1\\.24\\s+0\\.214")
  expect_manual_output_match(res, "low\\s+Odds ratio\\s+Std\\. err\\.\\s+z\\s+P>\\|z\\|")
  expect_manual_output_match(res, "\\(1\\)\\s+6\\.557805\\s+4\\.744692\\s+2\\.60\\s+0\\.009\\s+1\\.588176\\s+27\\.07811")
  expect_manual_output_match(res, "\\(1\\)\\s+\\.7662425\\s+\\.4430176\\s+-0\\.46\\s+0\\.645\\s+\\.2467334\\s+2\\.379603")
  expect_manual_output_match(res, "\\(1\\)\\s+\\.7755022\\s+\\.574951\\s+-0\\.34\\s+0\\.732\\s+\\.1813465\\s+3\\.316323")
  expect_manual_output_match(res, "\\(1\\)\\s+14\\.7669\\s+13\\.5669\\s+2\\.93\\s+0\\.003\\s+2\\.439264\\s+89\\.39633")
})

test_that("lincom: manual example 3 multiple-equation ratios after mlogit", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite i.site, nolog",
      "lincom [Prepaid]male + [Prepaid]nonwhite",
      "lincom [Prepaid]male + [Prepaid]nonwhite, rrr"
    ),
    data = "sysdsn1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_manual_output_match(res, "\\( 1\\)\\s+\\[Prepaid\\]male \\+ \\[Prepaid\\]nonwhite = 0")
  expect_manual_output_match(res, "\\(1\\)\\s+1\\.53647\\s+\\.3272489\\s+4\\.70\\s+0\\.000\\s+\\.8950741\\s+2\\.177866")
  expect_manual_output_match(res, "insure\\s+RRR\\s+Std\\. err\\.")
  expect_manual_output_match(res, "\\(1\\)\\s+4\\.648154\\s+1\\.521103\\s+4\\.70\\s+0\\.000\\s+2\\.447517\\s+8\\.827451")
})

test_that("lincom: R oracle recomputes regression contrasts and odds ratios", {
  d <- as.data.frame(haven::read_dta(manual_data_path("regress")))
  fit <- lm(y ~ x1 + x2 + x3, data = d)
  b <- coef(fit)
  V <- vcov(fit)
  L1 <- c(0, -1, 1, 0)
  e1 <- sum(L1 * b)
  se1 <- sqrt(drop(L1 %*% V %*% L1))
  expect_equal(round(e1, 7), 0.7645682)
  expect_equal(round(se1, 7), 0.9950282)

  L2 <- c(0, 3, 0, 500)
  e2 <- sum(L2 * b)
  se2 <- sqrt(drop(L2 %*% V %*% L2))
  expect_equal(round(e2, 6), 1.301825)
  expect_equal(round(se2, 6), 3.396624)

  lbw <- as.data.frame(haven::read_dta(manual_data_path("lbw3")))
  logit <- glm(low ~ age + lwd + factor(race) + smoke + ptd + ht + ui,
               data = lbw, family = binomial("logit"))
  beta <- coef(logit)
  or1 <- exp(beta["factor(race)2"] + beta["smoke"])
  or2 <- exp(beta["smoke"] - beta["factor(race)2"])
  expect_equal(round(unname(or1), 6), 6.557805)
  expect_equal(round(unname(or2), 7), 0.7662425)
})
