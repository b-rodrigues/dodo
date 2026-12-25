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
      "expoisson count i.treat i.age",
      "poisson count i.treat i.age, nolog"
    ),
    data = "cerebacc"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Exact Poisson regression\\s+Number of obs = 41")
  expect_manual_output_match(res, "Treatment\\s+-1\\.594306\\s+4\\s+0\\.0026\\s+-3\\.005089\\s+-\\s*\\.4701708")
  expect_manual_output_match(res, ">=60\\s+-\\s*\\.5112067\\s+10\\s+0\\.2794\\s+-1\\.416179\\s+\\.3429232")

  expect_manual_output_match(res, "Poisson regression\\s+Number of obs =\\s+41")
  expect_manual_output_match(res, "Log likelihood = -38\\.97981")
  expect_manual_output_match(res, "Treatment\\s+-1\\.594306\\s+\\.5573614\\s+-2\\.86\\s+0\\.004\\s+-2\\.686714\\s+-\\s*\\.5018975")
  expect_manual_output_match(res, ">=60\\s+-\\s*\\.5112067\\s+\\.4043525\\s+-1\\.26\\s+0\\.206\\s+-1\\.303723\\s+\\.2813096")
  expect_manual_output_match(res, "_cons\\s+\\.233344\\s+\\.2556594\\s+0\\.91\\s+0\\.361\\s+-\\s*\\.2677391\\s+\\.7344271")
})

test_that("expoisson: manual example 2 rate models with exposure, midp, and score replay", {
  res <- run_manual_example(
    c(
      'use "heartvalve.dta", clear',
      "expoisson deaths i.age i.valve, exposure(TAR) irr",
      "expoisson deaths age, exposure(TAR) irr midp nolog",
      "expoisson, test(score) irr"
    ),
    data = "heartvalve"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Exact Poisson regression\\s+Number of obs = 4")
  expect_manual_output_match(res, ">=55\\s+3\\.390401\\s+16\\s+0\\.0194\\s+1\\.182297\\s+11\\.86935")
  expect_manual_output_match(res, "Mitral\\s+\\.7190197\\s+10\\s+0\\.5889\\s+\\.2729881\\s+1\\.870068")
  expect_manual_output_match(res, "ln\\(TAR\\)\\s+1 \\(exposure\\)")

  expect_manual_output_match(res, "age\\s+3\\.489295\\s+16\\s+0\\.0099\\s+1\\.324926\\s+10\\.64922")
  expect_manual_output_match(res, "Note: Mid-p-value computed for the probabilities and CIs\\.")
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
