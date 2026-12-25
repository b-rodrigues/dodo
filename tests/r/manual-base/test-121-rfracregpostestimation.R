# Stata 19 Base Reference Manual — fracreg postestimation
# https://www.stata.com/manuals/rfracregpostestimation.pdf
#
# Example 1 predicts conditional means after fractional probit:
#   fracreg probit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole
#   predict mpart
#   summarize mpart
#
# Example 2 computes average marginal effects after logit and probit:
#   margins, dydx(mrate) post
#   estimates store logit / probit
#   estimates table logit probit, se
#
# Example 3 computes predictive margins over mrate = 0(.2)2.

test_that("fracreg postestimation: manual examples 1-2 predictions and average marginal effects", {
  res <- run_manual_example(
    c(
      'use "401k.dta", clear',
      "fracreg probit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole",
      "predict mpart",
      "summarize mpart",
      "fracreg logit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole, or",
      "margins, dydx(mrate) post",
      "estimates store logit",
      "quietly fracreg probit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole",
      "margins, dydx(mrate) post",
      "estimates store probit",
      "estimates table logit probit, se"
    ),
    data = "401k"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(option cm assumed\\)")
  expect_manual_output_match(res, "mpart\\s+4,075\\s+\\.8405767\\s+\\.0828094\\s+\\.6251739\\s+\\.9964518")

  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 4,075")
  expect_manual_output_match(res, "Model VCE: Robust")
  expect_manual_output_match(res, "Expression: Conditional mean of prate, predict\\(\\)")
  expect_manual_output_match(res, "dy/dx wrt: mrate")
  expect_manual_output_match(res, "mrate\\s+\\.1450106\\s+\\.0094558\\s+15\\.34\\s+0\\.000\\s+\\.1264776\\s+\\.1635436")
  expect_manual_output_match(res, "mrate\\s+\\.1335505\\s+\\.0087385\\s+15\\.28\\s+0\\.000\\s+\\.1164233\\s+\\.1506776")

  expect_manual_output_match(res, "Variable\\s+logit\\s+probit")
  expect_manual_output_match(res, "mrate\\s+\\.14501059\\s+\\.13355046")
  # Exact analytical probit AME SE is 0.0087385157 (within 1e-8 of central-diff rounding .00873851).
  expect_manual_output_match(res, "\\.00945578\\s+\\.0087385[12]")
  expect_manual_output_match(res, "Legend: b/se")
})

test_that("fracreg postestimation: manual example 3 predictive margins over mrate", {
  res <- run_manual_example(
    c(
      'use "401k.dta", clear',
      "quietly fracreg probit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole",
      "margins, at(mrate=(0(.2)2))"
    ),
    data = "401k"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 4,075")
  expect_manual_output_match(res, "Expression: Conditional mean of prate, predict\\(\\)")
  expect_manual_output_match(res, "1\\._at: mrate =\\s+0")
  expect_manual_output_match(res, "2\\._at: mrate =\\s+\\.2")
  expect_manual_output_match(res, "11\\._at: mrate =\\s+2")
  expect_manual_output_match(res, "1\\s+\\.780858\\s+\\.0052738\\s+148\\.06\\s+0\\.000\\s+\\.7705216\\s+\\.7911944")
  expect_manual_output_match(res, "2\\s+\\.8128364\\s+\\.003441\\s+236\\.22\\s+0\\.000\\s+\\.8060923\\s+\\.8195806")
  expect_manual_output_match(res, "6\\s+\\.9101957\\s+\\.0042293\\s+215\\.21\\s+0\\.000\\s+\\.9019065\\s+\\.9184849")
  expect_manual_output_match(res, "11\\s+\\.9719159\\s+\\.0040207\\s+241\\.73\\s+0\\.000\\s+\\.9640355\\s+\\.9797964")
})

test_that("fracreg postestimation: R oracle confirms predictions, AMEs, and margins", {
  d <- as.data.frame(haven::read_dta(manual_data_path("401k")))
  formula <- prate ~ mrate + ltotemp + I(ltotemp^2) + age + I(age^2) + sole
  fit_l <- suppressWarnings(glm(formula, data = d, family = binomial(link = "logit")))
  fit_p <- suppressWarnings(glm(formula, data = d, family = binomial(link = "probit")))

  mu_p <- fitted(fit_p)
  expect_equal(mean(mu_p), 0.8405767, tolerance = 5e-7)
  expect_equal(sd(mu_p), 0.0828094, tolerance = 5e-7)
  expect_equal(min(mu_p), 0.6251739, tolerance = 5e-7)
  expect_equal(max(mu_p), 0.9964518, tolerance = 5e-7)

  ame_l <- mean(fitted(fit_l) * (1 - fitted(fit_l))) * coef(fit_l)["mrate"]
  ame_p <- mean(dnorm(predict(fit_p))) * coef(fit_p)["mrate"]
  expect_equal(unname(ame_l), 0.1450106, tolerance = 5e-7)
  expect_equal(unname(ame_p), 0.1335505, tolerance = 5e-6)

  eta <- predict(fit_p)
  b <- coef(fit_p)["mrate"]
  grid <- seq(0, 2, by = 0.2)
  margins <- vapply(grid, function(v) mean(pnorm(eta + b * (v - d$mrate))), numeric(1))
  expect_equal(unname(margins[c(1, 2, 6, 11)]),
               c(0.780858, 0.8128364, 0.9101957, 0.9719159),
               tolerance = 5e-6)
})
