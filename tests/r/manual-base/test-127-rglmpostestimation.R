# Stata 19 Base Reference Manual — glm postestimation
# https://www.stata.com/manuals/rglmpostestimation.pdf
#
# Example 1 predicts means and deviance residuals after grouped binomial glm:
#   glm r ldose, family(binomial n) link(logit)
#   predict mu_logit
#   predict dr_logit, deviance
#   quietly glm r ldose, f(binomial n) l(cloglog)
#   predict mu_cl
#   predict dr_cl, d
#   format mu_logit dr_logit mu_cl dr_cl %9.5f
#   list r mu_logit dr_logit mu_cl dr_cl, sep(4)
#
# Example 2 runs a joint Wald test on beetle interactions:
#   glm r beetle##c.ldose, family(binomial n) link(cloglog)
#   testparm i.beetle beetle#c.ldose

test_that("glm postestimation: manual example 1 predicted means and deviance residuals", {
  res <- run_manual_example(
    c(
      'use "ldose.dta", clear',
      "glm r ldose, family(binomial n) link(logit)",
      "predict mu_logit",
      "predict dr_logit, deviance",
      "quietly glm r ldose, f(binomial n) l(cloglog)",
      "predict mu_cl",
      "predict dr_cl, d",
      "format mu_logit dr_logit mu_cl dr_cl %9.5f",
      "list r mu_logit dr_logit mu_cl dr_cl, sep(4)"
    ),
    data = "ldose"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(option mu assumed; predicted mean r\\)")
  expect_manual_output_match(res, "1\\.\\s+6\\s+3\\.45746\\s+1\\.28368\\s+5\\.58945\\s+0\\.18057")
  expect_manual_output_match(res, "2\\.\\s+13\\s+9\\.84167\\s+1\\.05969\\s+11\\.28067\\s+0\\.55773")
  expect_manual_output_match(res, "3\\.\\s+18\\s+22\\.45139\\s+-1\\.19611\\s+20\\.95422\\s+-0\\.80330")
  expect_manual_output_match(res, "4\\.\\s+28\\s+33\\.89761\\s+-1\\.59412\\s+30\\.36942\\s+-0\\.63439")
  expect_manual_output_match(res, "5\\.\\s+52\\s+50\\.09584\\s+0\\.60614\\s+47\\.77644\\s+1\\.28883")
  expect_manual_output_match(res, "6\\.\\s+53\\s+53\\.29092\\s+-0\\.12716\\s+54\\.14273\\s+-0\\.52366")
  expect_manual_output_match(res, "7\\.\\s+61\\s+59\\.22216\\s+1\\.25107\\s+61\\.11331\\s+-0\\.11878")
  expect_manual_output_match(res, "8\\.\\s+60\\s+58\\.74297\\s+1\\.59398\\s+59\\.94723\\s+0\\.32495")
})

test_that("glm postestimation: manual example 2 testparm joint interaction test", {
  res <- run_manual_example(
    c(
      'use "beetle.dta", clear',
      "glm r beetle##c.ldose, family(binomial n) link(cloglog)",
      "testparm i.beetle beetle#c.ldose"
    ),
    data = "beetle"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\( 1\\)\\s+\\[r\\]2\\.beetle = 0")
  expect_manual_output_match(res, "\\( 2\\)\\s+\\[r\\]3\\.beetle = 0")
  expect_manual_output_match(res, "\\( 3\\)\\s+\\[r\\]2\\.beetle#c\\.ldose = 0")
  expect_manual_output_match(res, "\\( 4\\)\\s+\\[r\\]3\\.beetle#c\\.ldose = 0")
  expect_manual_output_match(res, "chi2\\( 4\\) =\\s+249\\.69")
  expect_manual_output_match(res, "Prob > chi2 =\\s+0\\.0000")
})

test_that("glm postestimation: R oracle confirms means and deviance residuals", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ldose")))
  fit_logit <- glm(cbind(r, n - r) ~ ldose, data = d,
                   family = binomial(link = "logit"))
  fit_cloglog <- glm(cbind(r, n - r) ~ ldose, data = d,
                     family = binomial(link = "cloglog"))

  mu_logit <- fitted(fit_logit) * d$n
  mu_cl <- fitted(fit_cloglog) * d$n
  dr_logit <- residuals(fit_logit, type = "deviance")
  dr_cl <- residuals(fit_cloglog, type = "deviance")

  expect_equal(unname(mu_logit[1:4]),
               c(3.45746, 9.84167, 22.45139, 33.89761), tolerance = 5e-5)
  expect_equal(unname(mu_cl[1:4]),
               c(5.58945, 11.28067, 20.95422, 30.36942), tolerance = 5e-5)
  expect_equal(unname(dr_logit[1:4]),
               c(1.28368, 1.05969, -1.19611, -1.59412), tolerance = 5e-5)
  expect_equal(unname(dr_cl[1:4]),
               c(0.18057, 0.55773, -0.80330, -0.63439), tolerance = 5e-5)
})
