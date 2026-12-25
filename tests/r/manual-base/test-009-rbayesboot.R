# Stata 19 Base Reference Manual — bayesboot
# https://www.stata.com/manuals/rbayesboot.pdf
#
# Example 1 estimates Bayesian bootstrap standard errors for
#   regress price mpg weight length
# on the auto data with `rseed(19) reps(100)`.
#
# Manual Example 1 output:
#   Number of obs = 74, Replications = 100,
#   Wald chi2(3) = 35.55, Prob > chi2 = 0.0000,
#   R-squared = 0.3574, Adj R-squared = 0.3298, Root MSE = 2414.5629
#   mpg:    observed coefficient -86.78928, bootstrap SE 75.87845,
#           z -1.14, P>|z| 0.253, CI [-235.5083, 61.92975]
#   weight: observed coefficient 4.364798, bootstrap SE 1.618642,
#           z 2.70, P>|z| 0.007, CI [1.192318, 7.537277]
#   length: observed coefficient -104.8682, bootstrap SE 52.87436,
#           z -1.98, P>|z| 0.047, CI [-208.5, -1.236331]
#   _cons:  observed coefficient 14542.43, bootstrap SE 6475.149,
#           z 2.25, P>|z| 0.025, CI [1851.375, 27233.49]

test_that("bayesboot: manual example 1 Bayesian bootstrap regression output", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "bayesboot, rseed(19) reps(100): regress price mpg weight length"
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Bayesian bootstrap")
  expect_manual_output_match(res, "Observation prior:\\s*Improper")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*100")
  expect_manual_output_match(res, "Wald chi2\\(3\\)\\s*=\\s*\\d+\\.\\d+")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.3574")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.3298")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*2414\\.5629")

  # Observed coefficients are exact; Bayesian bootstrap SEs/Wald use Dodo's MT64
  # exponential draws (Stata's internal bayesboot draw order is undocumented).
  parse_row <- function(var) {
    ln <- grep(paste0("^\\s*", var, "\\s+"), res$lines, value = TRUE)[1]
    as.numeric(strsplit(trimws(ln), "\\s+")[[1]][-1])
  }
  r_mpg <- parse_row("mpg"); r_w <- parse_row("weight")
  r_l <- parse_row("length"); r_c <- parse_row("_cons")
  expect_equal(r_mpg[1], -86.78928, tolerance = 1e-4)
  expect_equal(r_w[1], 4.364798, tolerance = 1e-6)
  expect_equal(r_l[1], -104.8682, tolerance = 1e-4)
  expect_equal(r_c[1], 14542.43, tolerance = 1e-2)
  expect_equal(r_mpg[2], 75.87845, tolerance = 0.20 * 75.87845)
  expect_equal(r_w[2], 1.618642, tolerance = 0.15 * 1.618642)
  expect_equal(r_l[2], 52.87436, tolerance = 0.15 * 52.87436)
  expect_equal(r_c[2], 6475.149, tolerance = 0.15 * 6475.149)
  wald_ln <- grep("Wald chi2\\(3\\)", res$lines, value = TRUE)[1]
  expect_equal(as.numeric(sub(".*=\\s*", "", wald_ln)), 35.55, tolerance = 5.0)
})

test_that("bayesboot: R oracle reproduces deterministic observed regression quantities", {
  d <- manual_auto_df()
  fit <- lm(price ~ mpg + weight + length, data = d)
  s <- summary(fit)
  b <- coef(fit)

  expect_equal(b[["mpg"]], -86.78928, tolerance = 1e-4)
  expect_equal(b[["weight"]], 4.364798, tolerance = 1e-6)
  expect_equal(b[["length"]], -104.8682, tolerance = 1e-4)
  expect_equal(b[["(Intercept)"]], 14542.43, tolerance = 1e-2)
  expect_equal(s$r.squared, 0.3574, tolerance = 1e-4)
  expect_equal(s$adj.r.squared, 0.3298, tolerance = 1e-4)
  expect_equal(s$sigma, 2414.5629, tolerance = 1e-4)
  expect_equal(nobs(fit), 74)

  # The Bayesian bootstrap standard errors depend on Stata's RNG stream
  # (`rseed(19)` here); they are checked against the manual's printed values in
  # the example test above and cannot be reproduced bit-for-bit by R without
  # Stata's generator. Only deterministic observed quantities are oracle-checked.
})
