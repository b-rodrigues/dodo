# Stata 19 Base Reference Manual — expoisson
# https://www.stata.com/manuals/rexpoisson.pdf
#
# Example 1 fits exact and asymptotic Poisson models to cerebacc.dta:
#   expoisson count i.treat i.age
#   poisson count i.treat i.age, nolog
#
# Example 2 fits incidence-rate models to heartvalve.dta with exposure(TAR)
# and the midp and test(score) options.
#
# Example 3 compares the CMLE and MUE on fabricated data.

test_that("expoisson: manual example 1 exact coefficients and poisson comparison", {
  res <- run_manual_example(
    c(
      'use "cerebacc.dta", clear',
      "list",
      "tabulate treat age [fw=count]",
      "expoisson count i.treat i.age",
      'display "E_N=" e(N)',
      'display "E_k_indvars=" e(k_indvars)',
      'display "E_k_condvars=" e(k_condvars)',
      'display "E_sum_y=" e(sum_y)',
      'display "E_midp=" e(midp)',
      'display "E_k_groups=" e(k_groups)',
      'display "E_cmd=" e(cmd)',
      'display "E_depvar=" e(depvar)',
      "poisson count i.treat i.age, nolog"
    ),
    data = "cerebacc"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list
  expect_manual_output_match(res, "1\\.\\s+Control\\s+0\\s+40/59")
  expect_manual_output_match(res, "2\\.\\s+Control\\s+0\\s+>=60")
  expect_manual_output_match(res, "7\\.\\s+Control\\s+3\\s+40/59")
  expect_manual_output_match(res, "41\\.\\s+Treatment\\s+1\\s+40/59")

  # tabulate treat age [fw=count]
  expect_manual_output_match(res, "Control\\s+15\\s+10\\s+25")
  expect_manual_output_match(res, "Treatment\\s+4\\s+0\\s+4")
  expect_manual_output_match(res, "Total\\s+19\\s+10\\s+29")

  # expoisson count i.treat i.age
  expect_manual_output_match(res, "Exact Poisson regression\\s+Number of obs = 41")
  expect_manual_output_match(res, "Treatment\\s+-1\\.594306\\s+4\\s+0\\.0026\\s+-3\\.005089\\s+-\\s*\\.4701708")
  expect_manual_output_match(res, ">=60\\s+-\\s*\\.5112067\\s+10\\s+0\\.2794\\s+-1\\.416179\\s+\\.3429232")

  # Stored results e()
  expect_equal(manual_num(res, "E_N"), 41)
  expect_equal(manual_num(res, "E_k_indvars"), 2)
  expect_equal(manual_num(res, "E_k_condvars"), 0)
  expect_equal(manual_num(res, "E_sum_y"), 29)
  expect_equal(manual_num(res, "E_midp"), 0)
  expect_equal(manual_num(res, "E_k_groups"), 1)
  expect_identical(manual_tag(res, "E_cmd"), "expoisson")
  expect_identical(manual_tag(res, "E_depvar"), "count")

  # poisson count i.treat i.age, nolog
  expect_manual_output_match(res, "Poisson regression\\s+Number of obs =\\s+41")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*10\\.64")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0049")
  expect_manual_output_match(res, "Log likelihood = -38\\.97981")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s*0\\.1201")
  expect_manual_output_match(res, "Treatment\\s+-1\\.594306\\s+\\.5573614\\s+-2\\.86\\s+0\\.004\\s+-2\\.686714\\s+-\\s*\\.5018975")
  expect_manual_output_match(res, ">=60\\s+-\\s*\\.5112067\\s+\\.4043525\\s+-1\\.26\\s+0\\.206\\s+-1\\.303723\\s+\\.2813096")
  expect_manual_output_match(res, "_cons\\s+\\.233344\\s+\\.2556594\\s+0\\.91\\s+0\\.361\\s+-\\s*\\.2677391\\s+\\.7344271")
})

test_that("expoisson: manual example 2 rate models with exposure, midp, and score replay", {
  res <- run_manual_example(
    c(
      'use "heartvalve.dta", clear',
      "list",
      "expoisson deaths i.age i.valve, exposure(TAR) irr",
      "poisson deaths i.age i.valve, exposure(TAR) irr nolog",
      "ir deaths age TAR",
      "expoisson deaths age, exposure(TAR) irr midp nolog",
      'display "E2_N=" e(N)',
      'display "E2_sum_y=" e(sum_y)',
      'display "E2_midp=" e(midp)',
      'display "E2_exposure=" e(exposure)',
      "expoisson, test(score) irr"
    ),
    data = "heartvalve"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # list
  expect_manual_output_match(res, "1\\.\\s+<55\\s+Aortic\\s+4\\s+1259")
  expect_manual_output_match(res, "2\\.\\s+<55\\s+Mitral\\s+1\\s+2082")
  expect_manual_output_match(res, "3\\.\\s+>=55\\s+Aortic\\s+7\\s+1417")
  expect_manual_output_match(res, "4\\.\\s+>=55\\s+Mitral\\s+9\\s+1647")

  # expoisson deaths i.age i.valve, exposure(TAR) irr
  expect_manual_output_match(res, "Exact Poisson regression\\s+Number of obs = 4")
  expect_manual_output_match(res, ">=55\\s+3\\.390401\\s+16\\s+0\\.0194\\s+1\\.182297\\s+11\\.86935")
  expect_manual_output_match(res, "Mitral\\s+\\.7190197\\s+10\\s+0\\.5889\\s+\\.2729881\\s+1\\.870068")
  expect_manual_output_match(res, "ln\\(TAR\\)\\s+1 \\(exposure\\)")

  # poisson deaths i.age i.valve, exposure(TAR) irr nolog
  expect_manual_output_match(res, "Poisson regression\\s+Number of obs =\\s+4")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*7\\.62")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0222")
  expect_manual_output_match(res, "Log likelihood = -8\\.1747285")
  expect_manual_output_match(res, "Pseudo R2\\s*=\\s*0\\.3178")
  expect_manual_output_match(res, ">=55\\s+3\\.390401\\s+1\\.741967\\s+2\\.38\\s+0\\.017\\s+1\\.238537\\s+9\\.280965")
  expect_manual_output_match(res, "Mitral\\s+\\.7190197\\s+\\.3150492\\s+-0\\.75\\s+0\\.452\\s+\\.3046311\\s+1\\.6971")
  expect_manual_output_match(res, "_cons\\s+\\.0018142\\s+\\.0009191\\s+-12\\.46\\s+0\\.000\\s+\\.0006722\\s+\\.0048968")

  # ir deaths age TAR
  expect_manual_row_approx(res, "^\\s*(?:Number of deaths|Cases)\\b", c(16, 5, 21), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*(?:Time at risk|Person-time)\\b", c(3064, 3341, 6405), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*Incidence rate\\b", c(0.0052219, 0.0014966, 0.0032787), tol = 1e-7)
  expect_manual_row_approx(res, "^\\s*Inc\\. rate diff\\.", c(0.0037254, 0.00085, 0.0066007), tol = 1e-7)
  expect_manual_row_approx(res, "^\\s*Inc\\. rate ratio\\b", c(3.489295, 1.221441, 12.17875), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*Attr\\. frac\\. ex\\.", c(0.7134092, 0.1812948, 0.9178898), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*Attr\\. frac\\. pop\\b", c(0.5435498), tol = 1e-6)
  expect_manual_output_match(res, "Two-sided p-value = 0\\.0099")

  # expoisson deaths age, exposure(TAR) irr midp nolog
  expect_manual_output_match(res, "age\\s+3\\.489295\\s+16\\s+0\\.0099\\s+1\\.324926\\s+10\\.64922")
  expect_manual_output_match(res, "Note: Mid-p-value computed for the probabilities and CIs\\.")

  # Stored results e()
  expect_equal(manual_num(res, "E2_N"), 4)
  expect_equal(manual_num(res, "E2_sum_y"), 21)
  expect_equal(manual_num(res, "E2_midp"), 1)
  expect_identical(manual_tag(res, "E2_exposure"), "TAR")

  # expoisson, test(score) irr
  expect_manual_output_match(res, "age\\s+3\\.489295\\s+6\\.76528\\s+0\\.0113\\s+1\\.324926\\s+10\\.64922")
})

test_that("expoisson: manual example 3 MUE option for finite CMLE case", {
  res <- run_manual_example(
    c(
      "clear",
      "input y x",
      "0 2",
      "1 1",
      "1 0",
      "0 0",
      "0 .5",
      "1 .5",
      "2 .01",
      "3 .001",
      "4 .0001",
      "end",
      "expoisson y x, test(score)",
      "expoisson y x, test(score) mue(x) nolog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Exact Poisson regression\\s+Number of obs = 9")
  # R exact multinomial score under H0 is 2.9553152 (matches Dodo 2.955315;
  # 1e-6 rounding diff vs Stata manual's 2.955316).
  expect_manual_output_match(res, "x\\s+-1\\.534468\\s+2\\.95531[56]\\s+0\\.0810\\s+-3\\.761718\\s+\\.0485548")
  expect_manual_output_match(res, "x\\s+-1\\.309268\\*\\s+2\\.95531[56]\\s+0\\.0810\\s+-3\\.761718\\s+\\.0485548")
  expect_manual_output_match(res, "\\(\\*\\) median unbiased estimates \\(MUE\\)")
})

test_that("expoisson: R oracle confirms the Poisson comparison models and data", {
  c <- as.data.frame(haven::read_dta(manual_data_path("cerebacc")))
  expect_equal(dim(c), c(41L, 3L))
  fit_c <- glm(count ~ factor(treat) + factor(age), data = c,
               family = poisson())
  expect_equal(unname(coef(fit_c)),
               c(0.2333440, -1.5943059, -0.5112067), tolerance = 5e-7)

  h <- as.data.frame(haven::read_dta(manual_data_path("heartvalve")))
  expect_equal(nrow(h), 4)
  fit_h <- glm(deaths ~ factor(age) + factor(valve) + offset(log(TAR)),
               data = h, family = poisson())
  expect_equal(unname(exp(coef(fit_h))),
               c(0.001814224, 3.390400818, 0.719019727), tolerance = 5e-7)
})
