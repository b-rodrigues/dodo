# Stata 19 Base Reference Manual — estat ic
# https://www.stata.com/manuals/restatic.pdf
#
# Examples 1 and 2 compare mlogit models on sysdsn1.dta using AIC/BIC and the
# all option (AIC, BIC, AICc, CAIC). Example 3 uses mixed REML models with n()
# and df() overrides; it is an estimation-option illustration rather than an
# information-criterion calculation.

test_that("estat ic: manual examples 1-2 mlogit information criteria", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite",
      "estat ic",
      "mlogit insure age male nonwhite i.site",
      "estat ic",
      "mlogit insure age male nonwhite if age < 30",
      "estat ic, all",
      "mlogit insure age male nonwhite i.site if age < 30",
      "estat ic, all"
    ),
    data = "sysdsn1"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Akaike.s information criterion and Bayesian information criterion")
  expect_manual_output_match(res, "\\.\\s+615\\s+-555\\.8545\\s+-545\\.5833\\s+8\\s+1107\\.167\\s+1142\\.54")
  expect_manual_output_match(res, "\\.\\s+615\\s+-555\\.8545\\s+-534\\.3616\\s+12\\s+1092\\.723\\s+1145\\.783")
  expect_manual_output_match(res, "Note: BIC uses N = number of observations\\.")

  expect_manual_output_match(res, "Information criteria")
  expect_manual_output_match(res, "\\.\\s+87\\s+-76\\.93025\\s+-70\\.36684\\s+8")
  expect_manual_output_match(res, "\\.\\s+87\\s+-76\\.93025\\s+-66\\.03298\\s+12")
  expect_manual_output_match(res, "\\.\\s+156\\.7337\\s+176\\.4609\\s+158\\.5798\\s+184\\.4609")
  expect_manual_output_match(res, "\\.\\s+156\\.066\\s+185\\.6569\\s+160\\.2822\\s+197\\.6569")
  expect_manual_output_match(res, "AICc is corrected Akaike.s information criterion\\.")
  expect_manual_output_match(res, "CAIC is consistent Akaike.s information criterion\\.")
})

test_that("estat ic: R oracle reproduces mlogit log likelihoods and information criteria", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  d$insure <- factor(as.integer(d$insure), levels = 1:3,
                     labels = c("Indemnity", "Prepaid", "Uninsure"))
  needed <- c("insure", "age", "male", "nonwhite", "site")
  d <- d[complete.cases(d[, needed]), ]
  expect_equal(nrow(d), 615)

  ll_null <- function(y) {
    n <- as.numeric(table(y))
    sum(n * log(n / sum(n)))
  }
  ic <- function(ll, ll0, N, k) {
    aic <- -2 * ll + 2 * k
    c(N = N, ll0 = ll0, ll = ll, df = k, AIC = aic,
      BIC = -2 * ll + k * log(N),
      AICc = aic + 2 * k * (k + 1) / (N - k - 1),
      CAIC = -2 * ll + k * (log(N) + 1))
  }

  fit1 <- nnet::multinom(insure ~ age + male + nonwhite, data = d, trace = FALSE)
  fit2 <- nnet::multinom(insure ~ age + male + nonwhite + factor(site),
                         data = d, trace = FALSE)
  vals1 <- ic(as.numeric(logLik(fit1)), ll_null(d$insure), nrow(d),
              length(coef(fit1)))
  vals2 <- ic(as.numeric(logLik(fit2)), ll_null(d$insure), nrow(d),
              length(coef(fit2)))
  expect_equal(unname(vals1[c("N", "df", "AIC", "BIC")]),
               c(615, 8, 1107.167, 1142.54), tolerance = 2e-3)
  expect_equal(unname(vals2[c("N", "df", "AIC", "BIC")]),
               c(615, 12, 1092.723, 1145.783), tolerance = 2e-3)

  d2 <- d[d$age < 30, ]
  expect_equal(nrow(d2), 87)
  fit3 <- nnet::multinom(insure ~ age + male + nonwhite, data = d2, trace = FALSE)
  fit4 <- nnet::multinom(insure ~ age + male + nonwhite + factor(site),
                         data = d2, trace = FALSE)
  vals3 <- ic(as.numeric(logLik(fit3)), ll_null(d2$insure), nrow(d2),
              length(coef(fit3)))
  vals4 <- ic(as.numeric(logLik(fit4)), ll_null(d2$insure), nrow(d2),
              length(coef(fit4)))
  expect_equal(unname(vals3[c("N", "ll0", "ll", "df")]),
               c(87, -76.93025, -70.36684, 8), tolerance = 2e-3)
  expect_equal(unname(vals3[c("AIC", "BIC", "AICc", "CAIC")]),
               c(156.7337, 176.4609, 158.5798, 184.4609), tolerance = 2e-3)
  expect_equal(unname(vals4[c("N", "ll0", "ll", "df")]),
               c(87, -76.93025, -66.03298, 12), tolerance = 2e-3)
  expect_equal(unname(vals4[c("AIC", "BIC", "AICc", "CAIC")]),
               c(156.066, 185.6569, 160.2822, 197.6569), tolerance = 2e-3)
})
