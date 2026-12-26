# Stata 19 Base Reference Manual — margins
# https://www.stata.com/manuals/rmargins.pdf
#
# Example 1 predictive margins after regression on margex:
#   use margex; regress y i.sex i.group; margins sex
# Example 2 predictive margins after logistic:
#   logistic outcome i.sex i.group; margins sex
# Example 3 margins evaluated at covariate means:
#   margins sex, atmeans

test_that("margins: manual examples 1-3 predictive margins after regress and logistic", {
  res <- run_manual_example(
    c(
      'use "margex.dta", clear',
      "regress y i.sex i.group",
      "margins sex",
      "logistic outcome i.sex i.group",
      "margins sex",
      "margins sex, atmeans"
    ),
    data = "margex"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "Model VCE: OLS")
  expect_manual_output_match(res, "Expression: Linear prediction, predict\\(\\)")
  # Approx (1e-5): last-digit rounding vs Stata margins output.
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(60.56034, 0.5781782, 104.74, 0.000, 59.42668, 61.69401), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Female\\s+", c(78.88236, 0.5772578, 136.65, 0.000, 77.7505, 80.01422), tol = 1e-4)

  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Pr\\(outcome\\), predict\\(\\)")
  expect_manual_output_match(res, "Male\\s+\\.1286796\\s+\\.0111424\\s+11\\.55\\s+0\\.000\\s+\\.106841\\s+\\.1505182")
  expect_manual_output_match(res, "Female\\s+\\.1905087\\s+\\.0089719\\s+21\\.23\\s+0\\.000\\s+\\.1729241\\s+\\.2080933")

  expect_manual_output_match(res, "Adjusted predictions\\s+Number of obs = 3,000")
  expect_manual_output_match(res, "1\\.group = \\.3996667 \\(mean\\)")
  expect_manual_output_match(res, "2\\.group = \\.3726667 \\(mean\\)")
  expect_manual_output_match(res, "3\\.group = \\.2276667 \\(mean\\)")
  expect_manual_row_approx(res, "^\\s*Male\\s+", c(0.0966105, 0.0089561, 10.79, 0.000, 0.0790569, 0.1141641), tol = 1e-5)
  expect_manual_output_match(res, "Female\\s+\\.1508362\\s+\\.0118064\\s+12\\.78\\s+0\\.000\\s+\\.127696\\s+\\.1739764")
})

test_that("margins: R oracle reproduces predictive margins and atmeans predictions", {
  d <- as.data.frame(haven::read_dta(manual_data_path("margex")))
  expect_equal(nrow(d), 3000)

  m_ols <- lm(y ~ factor(sex) + factor(group), data = d)
  d_male <- d; d_male$sex <- 0
  d_female <- d; d_female$sex <- 1
  expect_equal(round(mean(predict(m_ols, newdata = d_male)), 5), 60.56034)
  expect_equal(round(mean(predict(m_ols, newdata = d_female)), 5), 78.88236)

  m_logit <- glm(outcome ~ factor(sex) + factor(group), data = d, family = binomial("logit"))
  expect_equal(round(mean(predict(m_logit, newdata = d_male, type = "response")), 7), 0.1286796)
  expect_equal(round(mean(predict(m_logit, newdata = d_female, type = "response")), 7), 0.1905087)

  expect_equal(round(as.numeric(prop.table(table(d$group))), 7),
               c(0.3996667, 0.3726667, 0.2276667))
  Xbar <- colMeans(model.matrix(m_logit))
  b <- coef(m_logit)
  X_male <- Xbar; X_male["factor(sex)1"] <- 0
  X_female <- Xbar; X_female["factor(sex)1"] <- 1
  p_male <- plogis(sum(b * X_male))
  p_female <- plogis(sum(b * X_female))
  expect_equal(round(p_male, 7), 0.0966105)
  expect_equal(round(p_female, 7), 0.1508362)
})
