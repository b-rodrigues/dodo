# Stata 19 Base Reference Manual — estimates stats
# https://www.stata.com/manuals/restimatesstats.pdf
#
# Remarks compare logistic models on auto.dta:
#   logistic foreign mpg weight displ
#   estimates stats
#   estimates store full
#   logistic foreign mpg weight
#   estimates store sub
#   estimates stats full sub
#   estimates stats full sub, all

test_that("estimates stats: manual logistic model-selection tables and r(S)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "logistic foreign mpg weight displ",
      "estimates stats",
      "estimates store full",
      "logistic foreign mpg weight",
      "estimates store sub",
      "estimates stats full sub",
      "matrix SELSTATS = r(S)",
      'display "STAT_N1=" SELSTATS[1, 1]',
      'display "STAT_LL01=" SELSTATS[1, 2]',
      'display "STAT_LL1=" SELSTATS[1, 3]',
      'display "STAT_DF1=" SELSTATS[1, 4]',
      'display "STAT_AIC1=" SELSTATS[1, 5]',
      'display "STAT_BIC1=" SELSTATS[1, 6]',
      'display "STAT_LL2=" SELSTATS[2, 3]',
      'display "STAT_DF2=" SELSTATS[2, 4]',
      'display "STAT_AIC2=" SELSTATS[2, 5]',
      'display "STAT_BIC2=" SELSTATS[2, 6]',
      "estimates stats full sub, all"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Akaike.s information criterion and Bayesian information criterion")
  expect_manual_output_match(res, "\\\\.\\s+74\\s+-45\\.03321\\s+-20\\.59083\\s+4\\s+49\\.18167\\s+58\\.39793")
  expect_manual_output_match(res, "Note: BIC uses N = number of observations\\.")

  expect_manual_output_match(res, "full\\s+74\\s+-45\\.03321\\s+-20\\.59083\\s+4\\s+49\\.18167\\s+58\\.39793")
  expect_manual_output_match(res, "sub\\s+74\\s+-45\\.03321\\s+-27\\.17516\\s+3\\s+60\\.35031\\s+67\\.26251")

  expect_manual_output_match(res, "full\\s+49\\.18167\\s+58\\.39793\\s+49\\.76138\\s+62\\.39793")
  expect_manual_output_match(res, "sub\\s+60\\.35031\\s+67\\.26251\\s+60\\.69317\\s+70\\.26251")
  expect_manual_output_match(res, "AICc is corrected Akaike.s information criterion\\.")
  expect_manual_output_match(res, "CAIC is consistent Akaike.s information criterion\\.")

  expect_equal(manual_num(res, "STAT_N1"), 74)
  expect_equal(manual_num(res, "STAT_LL01"), -45.03321, tolerance = 5e-5)
  expect_equal(manual_num(res, "STAT_LL1"), -20.59083, tolerance = 5e-5)
  expect_equal(manual_num(res, "STAT_DF1"), 4)
  expect_equal(manual_num(res, "STAT_AIC1"), 49.18167, tolerance = 5e-5)
  expect_equal(manual_num(res, "STAT_BIC1"), 58.39793, tolerance = 5e-5)
  expect_equal(manual_num(res, "STAT_LL2"), -27.17516, tolerance = 5e-5)
  expect_equal(manual_num(res, "STAT_DF2"), 3)
  expect_equal(manual_num(res, "STAT_AIC2"), 60.35031, tolerance = 5e-5)
  expect_equal(manual_num(res, "STAT_BIC2"), 67.26251, tolerance = 5e-5)
})

test_that("estimates stats: R oracle reproduces likelihoods and criteria", {
  a <- as.data.frame(manual_auto_df())
  a$foreign <- as.numeric(a$foreign)

  full <- glm(foreign ~ mpg + weight + displacement, data = a,
              family = binomial())
  sub <- glm(foreign ~ mpg + weight, data = a, family = binomial())
  # Constant-only likelihood for 22 foreign and 52 domestic observations.
  ll0 <- 22 * log(22 / 74) + 52 * log(52 / 74)

  ic <- function(fit, N, k) {
    ll <- as.numeric(logLik(fit))
    c(ll0 = ll0, ll = ll, AIC = -2 * ll + 2 * k,
      BIC = -2 * ll + k * log(N),
      AICc = -2 * ll + 2 * k + 2 * k * (k + 1) / (N - k - 1),
      CAIC = -2 * ll + k * (log(N) + 1))
  }

  full_ic <- ic(full, 74, 4)
  sub_ic <- ic(sub, 74, 3)
  expect_equal(unname(full_ic[c("ll0", "ll", "AIC", "BIC")]),
               c(-45.03321, -20.59083, 49.18167, 58.39793),
               tolerance = 5e-4)
  expect_equal(unname(full_ic[c("AICc", "CAIC")]),
               c(49.76138, 62.39793), tolerance = 5e-4)
  expect_equal(unname(sub_ic[c("ll0", "ll", "AIC", "BIC")]),
               c(-45.03321, -27.17516, 60.35031, 67.26251),
               tolerance = 5e-4)
  expect_equal(unname(sub_ic[c("AICc", "CAIC")]),
               c(60.69317, 70.26251), tolerance = 5e-4)
})
