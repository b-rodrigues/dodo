# Stata 19 Base Reference Manual — fracreg
# https://www.stata.com/manuals/rfracreg.pdf
#
# Examples 1-3 on 401k.dta:
#   summarize prate
#   fracreg probit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole
#   fracreg logit  prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole
#   fracreg logit  prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole, or

test_that("fracreg: manual examples 1-3 fractional probit, logit, and odds ratios", {
  res <- run_manual_example(
    c(
      'use "401k.dta", clear',
      "summarize prate",
      "fracreg probit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole",
      "fracreg logit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole",
      "fracreg logit prate mrate c.ltotemp##c.ltotemp c.age##c.age i.sole, or"
    ),
    data = "401k"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "prate\\s+4,075\\s+\\.840607\\s+\\.1874841\\s+\\.0036364\\s+1")

  # Example 1: fractional probit.
  expect_manual_output_match(res, "Fractional probit regression\\s+Number of obs = 4,075")
  expect_manual_output_match(res, "Wald chi2\\(6\\)\\s+=\\s+815\\.88")
  expect_manual_output_match(res, "Log pseudolikelihood = -1674\\.6232\\s+Pseudo R2\\s+=\\s+0\\.0632")
  expect_manual_output_match(res, "mrate\\s+\\.5859715\\s+\\.0387616\\s+15\\.12\\s+0\\.000\\s+\\.5100002\\s+\\.6619429")
  expect_manual_output_match(res, "ltotemp\\s+-\\s*\\.6102767\\s+\\.0615052\\s+-9\\.92\\s+0\\.000\\s+-\\s*\\.7308246\\s+-\\s*\\.4897288")
  expect_manual_output_match(res, "c\\.ltotemp\\s+\\.0313576\\s+\\.003975\\s+7\\.89\\s+0\\.000\\s+\\.0235667\\s+\\.0391484")
  expect_manual_output_match(res, "age\\s+\\.0273266\\s+\\.0031926\\s+8\\.56\\s+0\\.000\\s+\\.0210691\\s+\\.033584")
  expect_manual_output_match(res, "c\\.age#c\\.age\\s+-\\s*\\.0003159\\s+\\.0000875\\s+-3\\.61\\s+0\\.000\\s+-\\s*\\.0004874\\s+-\\s*\\.0001443")
  expect_manual_output_match(res, "Only plan\\s+\\.0683196\\s+\\.0272091\\s+2\\.51\\s+0\\.012\\s+\\.0149908\\s+\\.1216484")
  expect_manual_output_match(res, "_cons\\s+3\\.25991\\s+\\.2323929\\s+14\\.03\\s+0\\.000\\s+2\\.804429\\s+3\\.715392")

  # Example 2: fractional logit.
  expect_manual_output_match(res, "Fractional logistic regression\\s+Number of obs = 4,075")
  expect_manual_output_match(res, "Wald chi2\\(6\\)\\s+=\\s+817\\.73")
  expect_manual_output_match(res, "Log pseudolikelihood = -1673\\.5566\\s+Pseudo R2\\s+=\\s+0\\.0638")
  expect_manual_output_match(res, "mrate\\s+1\\.143516\\s+\\.074748\\s+15\\.30\\s+0\\.000\\s+\\.9970125\\s+1\\.290019")
  expect_manual_output_match(res, "ltotemp\\s+-1\\.103275\\s+\\.1130667\\s+-9\\.76\\s+0\\.000\\s+-1\\.324882\\s+-\\s*\\.8816687")
  expect_manual_output_match(res, "c\\.ltotemp\\s+\\.0565782\\s+\\.0072883\\s+7\\.76\\s+0\\.000\\s+\\.0422934\\s+\\.070863")
  expect_manual_output_match(res, "age\\s+\\.0512643\\s+\\.0059399\\s+8\\.63\\s+0\\.000\\s+\\.0396223\\s+\\.0629064")
  expect_manual_output_match(res, "c\\.age#c\\.age\\s+-\\s*\\.0005891\\s+\\.0001645\\s+-3\\.58\\s+0\\.000\\s+-\\s*\\.0009114\\s+-\\s*\\.0002667")
  expect_manual_output_match(res, "Only plan\\s+\\.1137479\\s+\\.0507762\\s+2\\.24\\s+0\\.025\\s+\\.0142284\\s+\\.2132674")
  expect_manual_output_match(res, "_cons\\s+5\\.747761\\s+\\.4294386\\s+13\\.38\\s+0\\.000\\s+4\\.906077\\s+6\\.589445")

  # Example 3: odds ratios from the fractional logit.
  expect_manual_output_match(res, "prate\\s+Odds ratio")
  expect_manual_output_match(res, "mrate\\s+3\\.137781\\s+\\.2345429\\s+15\\.30\\s+0\\.000\\s+2\\.710173\\s+3\\.632857")
  expect_manual_output_match(res, "ltotemp\\s+\\.3317826\\s+\\.0375136\\s+-9\\.76\\s+0\\.000\\s+\\.2658343\\s+\\.4140913")
  expect_manual_output_match(res, "c\\.ltotemp\\s+1\\.058209\\s+\\.0077125\\s+7\\.76\\s+0\\.000\\s+1\\.043201\\s+1\\.073434")
  expect_manual_output_match(res, "age\\s+1\\.052601\\s+\\.0062524\\s+8\\.63\\s+0\\.000\\s+1\\.040418\\s+1\\.064927")
  expect_manual_output_match(res, "c\\.age#c\\.age\\s+\\.9994111\\s+\\.0001644\\s+-3\\.58\\s+0\\.000\\s+\\.999089\\s+\\.9997333")
  expect_manual_output_match(res, "Only plan\\s+1\\.12047\\s+\\.0568932\\s+2\\.24\\s+0\\.025\\s+1\\.01433\\s+1\\.237716")
  expect_manual_output_match(res, "_cons\\s+313\\.4879\\s+134\\.6238\\s+13\\.38\\s+0\\.000\\s+135\\.1083\\s+727\\.3771")
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")
})

test_that("fracreg: R oracle reproduces fractional logit/probit coefficients and robust SE", {
  d <- as.data.frame(haven::read_dta(manual_data_path("401k")))
  expect_equal(nrow(d), 4075)
  expect_equal(mean(d$prate), 0.840607, tolerance = 5e-7)
  expect_equal(sd(d$prate), 0.1874841, tolerance = 5e-7)

  formula <- prate ~ mrate + ltotemp + I(ltotemp^2) + age + I(age^2) + sole
  fit_l <- suppressWarnings(glm(formula, data = d, family = binomial(link = "logit")))
  fit_p <- suppressWarnings(glm(formula, data = d, family = binomial(link = "probit")))

  expect_equal(unname(coef(fit_l)),
               c(5.747761, 1.143516, -1.103275, 0.0565782,
                 0.0512643, -0.0005891, 0.1137479), tolerance = 5e-5)
  expect_equal(unname(coef(fit_p)),
               c(3.25991, 0.5859715, -0.6102767, 0.0313576,
                 0.0273266, -0.0003159, 0.0683196), tolerance = 5e-5)
  y <- d$prate
  ll_l <- sum(y * log(fitted(fit_l)) + (1 - y) * log(1 - fitted(fit_l)))
  ll_p <- sum(y * log(fitted(fit_p)) + (1 - y) * log(1 - fitted(fit_p)))
  expect_equal(ll_l, -1673.5566, tolerance = 5e-3)
  expect_equal(ll_p, -1674.6232, tolerance = 5e-3)

  # Robust sandwich SE for mrate in the fractional logit.
  X <- model.matrix(formula, data = d)
  mu <- fitted(fit_l)
  B <- crossprod(X * sqrt(mu * (1 - mu)))
  V <- solve(B) %*% crossprod(X * (d$prate - mu)) %*% solve(B)
  expect_equal(unname(sqrt(diag(V))[2]), 0.074748, tolerance = 2e-5)
})
