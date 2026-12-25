# Stata 19 Base Reference Manual — fp
# https://www.stata.com/manuals/rfp.pdf
#
# Example 1 fits fractional polynomial models to the IgG data:
#   fp <age>, scale center: regress sqrtigg <age>
#   fp <age>, dimension(4) center replace: regress sqrtigg <age>
#   fp <age>, center fp(1 2 3 4) replace: regress sqrtigg <age>
#   predict fit1; label variable fit1 "Quartic"
#   fp <age>, center fp(-2 2) replace: regress sqrtigg <age>
#   predict fit2; label variable fit2 "FP 2"

test_that("fp: manual example 1 FP2 selection, FP4, quartic, and fixed FP2 models", {
  res <- run_manual_example(
    c(
      'use "igg.dta", clear',
      "fp <age>, scale center: regress sqrtigg <age>",
      "fp <age>, dimension(4) center replace: regress sqrtigg <age>",
      "fp <age>, center fp(1 2 3 4) replace: regress sqrtigg <age>",
      "predict fit1",
      'label variable fit1 "Quartic"',
      "fp <age>, center fp(-2 2) replace: regress sqrtigg <age>",
      "predict fit2",
      'label variable fit2 "FP 2"'
    ),
    data = "igg"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Default FP2 search: 44 models, best powers (-2, 2).
  expect_manual_output_match(res, "\\(fitting 44 models\\)")
  expect_manual_output_match(res, "Fractional polynomial comparisons:")
  expect_manual_output_match(res, "omitted\\s+4\\s+427\\.539\\s+0\\.497\\s+108\\.090\\s+0\\.000")
  expect_manual_output_match(res, "linear\\s+3\\s+337\\.561\\s+0\\.428\\s+18\\.113\\s+0\\.000\\s+1")
  expect_manual_output_match(res, "m = 1\\s+2\\s+327\\.436\\s+0\\.421\\s+7\\.987\\s+0\\.020\\s+0")
  expect_manual_output_match(res, "m = 2\\s+0\\s+319\\.448\\s+0\\.416\\s+0\\.000\\s+--\\s+-2 2")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+298")
  expect_manual_output_match(res, "F\\(2, 295\\)\\s+=\\s+64\\.49")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.3042")
  expect_manual_output_match(res, "Adj R-squared\\s+=\\s+0\\.2995")
  expect_manual_output_match(res, "Root MSE\\s+=\\s+\\.41566")
  expect_manual_output_match(res, "age_1\\s+-\\s*\\.1562156\\s+\\.027416\\s+-5\\.70\\s+0\\.000\\s+-\\s*\\.2101713\\s+-\\s*\\.10226")
  expect_manual_output_match(res, "age_2\\s+\\.0148405\\s+\\.0027767\\s+5\\.34\\s+0\\.000\\s+\\.0093757\\s+\\.0203052")
  expect_manual_output_match(res, "_cons\\s+2\\.283145\\s+\\.0305739\\s+74\\.68\\s+0\\.000\\s+2\\.222974\\s+2\\.343315")

  # FP4 search: 494 models, best powers (0 3 3 3).
  expect_manual_output_match(res, "\\(fitting 494 models\\)")
  expect_manual_output_match(res, "m = 4\\s+0\\s+317\\.744\\s+0\\.416\\s+0\\.000\\s+--\\s+0 3 3 3")
  expect_manual_output_match(res, "F\\(4, 293\\)\\s+=\\s+32\\.63")
  expect_manual_output_match(res, "age_1\\s+\\.8761824\\s+\\.1898721\\s+4\\.61\\s+0\\.000\\s+\\.5024962\\s+1\\.249869")
  expect_manual_output_match(res, "age_2\\s+-\\s*\\.1922029\\s+\\.0684934\\s+-2\\.81\\s+0\\.005\\s+-\\s*\\.3270044\\s+-\\s*\\.0574015")
  expect_manual_output_match(res, "age_3\\s+\\.2043794\\s+\\.074947\\s+2\\.73\\s+0\\.007\\s+\\.0568767\\s+\\.3518821")
  expect_manual_output_match(res, "age_4\\s+-\\s*\\.0560067\\s+\\.0212969\\s+-2\\.63\\s+0\\.009\\s+-\\s*\\.097921\\s+-\\s*\\.0140924")
  expect_manual_output_match(res, "_cons\\s+2\\.238735\\s+\\.0482705\\s+46\\.38\\s+0\\.000\\s+2\\.143734\\s+2\\.333736")

  # Conventional quartic fp(1 2 3 4).
  expect_manual_output_match(res, "F\\(4, 293\\)\\s+=\\s+32\\.65")
  expect_manual_output_match(res, "age_1\\s+2\\.047831\\s+\\.4595962\\s+4\\.46\\s+0\\.000\\s+1\\.143302\\s+2\\.952359")
  expect_manual_output_match(res, "age_2\\s+-1\\.058902\\s+\\.2822803\\s+-3\\.75\\s+0\\.000\\s+-1\\.614456\\s+-\\s*\\.5033479")
  expect_manual_output_match(res, "age_3\\s+\\.2284917\\s+\\.0667591\\s+3\\.42\\s+0\\.001\\s+\\.0971037\\s+\\.3598798")
  expect_manual_output_match(res, "age_4\\s+-\\s*\\.0168534\\s+\\.0053321\\s+-3\\.16\\s+0\\.002\\s+-\\s*\\.0273475\\s+-\\s*\\.0063594")
  expect_manual_output_match(res, "_cons\\s+2\\.240012\\s+\\.0480157\\s+46\\.65\\s+0\\.000\\s+2\\.145512\\s+2\\.334511")

  # Explicit FP2 powers (-2 2) reproduce the selected FP2 model.
  expect_manual_output_match(res, "F\\(2, 295\\)\\s+=\\s+64\\.49")
  expect_gte(sum(grepl("age_1\\s+-\\s*\\.1562156\\s+\\.027416", res$lines)), 2L)
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
})

test_that("fp: R oracle reproduces centered FP2 and quartic coefficients", {
  d <- as.data.frame(haven::read_dta(manual_data_path("igg")))
  x <- as.numeric(d$age)
  y <- as.numeric(d$sqrtigg)
  c0 <- mean(x)

  fit_fp2 <- lm(y ~ I(x^-2 - c0^-2) + I(x^2 - c0^2))
  expect_equal(unname(coef(fit_fp2)),
               c(2.283145, -0.1562156, 0.0148405), tolerance = 5e-5)
  expect_equal(summary(fit_fp2)$r.squared, 0.3042, tolerance = 5e-4)
  expect_equal(summary(fit_fp2)$adj.r.squared, 0.2995, tolerance = 5e-4)

  fit_q <- lm(y ~ I(x - c0) + I(x^2 - c0^2) +
                I(x^3 - c0^3) + I(x^4 - c0^4))
  expect_equal(unname(coef(fit_q)),
               c(2.240012, 2.047831, -1.058902, 0.2284917, -0.0168534),
               tolerance = 5e-5)
  expect_equal(summary(fit_q)$r.squared, 0.3083, tolerance = 5e-4)
})
