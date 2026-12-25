# Stata 19 Base Reference Manual — hetregress
# https://www.stata.com/manuals/rhetregress.pdf
#
# Example 1 fits a maximum-likelihood multiplicative heteroskedastic regression
# on foodexp.dta and transforms the variance intercept with nlcom:
#   regress food_exp income
#   rvpplot income, yline(0)
#   generate double logincome = ln(income)
#   hetregress food_exp income, het(logincome)
#   nlcom (sigma2: exp(_b[lnsigma2:_cons]))
#
# Example 2 fits a two-step GLS groupwise-heteroskedastic salary model on
# salary.dta and tests female-specific slopes with lincom:
#   regress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac)
#   estat hettest i.female
#   hetregress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac),
#       het(i.female) twostep
#   lincom priorexp + 1.female#c.priorexp
#   lincom yrrank + 1.female#c.yrrank

test_that("hetregress: manual example 1 maximum-likelihood heteroskedastic regression", {
  res <- run_manual_example(
    c(
      'use "foodexp.dta", clear',
      "regress food_exp income",
      "rvpplot income, yline(0)",
      "generate double logincome = ln(income)",
      "hetregress food_exp income, het(logincome)",
      "nlcom (sigma2: exp(_b[lnsigma2:_cons]))"
    ),
    data = "foodexp"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Heteroskedastic linear regression\\s+Number of obs\\s+=\\s+40")
  expect_manual_output_match(res, "ML estimation")
  expect_manual_output_match(res, "Wald chi2\\(1\\)\\s+=\\s+135\\.11")
  # Iteration 4 exact log likelihood is -225.71519 (Stata header prints -225.7152).
  expect_manual_output_match(res, "Log likelihood = -225\\.715(19|2)\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "income\\s+10\\.63444\\s+\\.9148876\\s+11\\.62\\s+0\\.000\\s+8\\.841295\\s+12\\.42759")
  expect_manual_output_match(res, "_cons\\s+76\\.07294\\s+7\\.369143\\s+10\\.32\\s+0\\.000\\s+61\\.62969\\s+90\\.5162")

  expect_manual_output_match(res, "lnsigma2")
  expect_manual_output_match(res, "logincome\\s+2\\.769762\\s+\\.448160[67]\\s+6\\.18\\s+0\\.000\\s+1\\.891383\\s+3\\.648141")
  expect_manual_output_match(res, "_cons\\s+\\.468405[12]\\s+1\\.310337\\s+0\\.36\\s+0\\.721\\s+-\\s*2\\.099809\\s+3\\.036619")
  expect_manual_output_match(res, "LR test of lnsigma2=0: chi2\\(1\\) = 19\\.59\\s+Prob > chi2 = 0\\.0000")

  expect_manual_output_match(res, "sigma2: exp\\(_b\\[lnsigma2:_cons\\]\\)")
  expect_manual_output_match(res, "sigma2\\s+1\\.59744[45]\\s+2\\.093191\\s+0\\.76\\s+0\\.445\\s+-\\s*2\\.505135\\s+5\\.700024")
})

test_that("hetregress: manual example 2 two-step GLS groupwise heteroskedasticity", {
  res <- run_manual_example(
    c(
      'use "salary.dta", clear',
      "regress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac)",
      "estat hettest i.female",
      "hetregress salary i.female##(c.priorexp c.yrrank c.yrbg c.salfac), het(i.female) twostep",
      "lincom priorexp + 1.female#c.priorexp",
      "lincom yrrank + 1.female#c.yrrank"
    ),
    data = "salary"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs\\s+=\\s+725")
  expect_manual_output_match(res, "F\\(9, 715\\)\\s+=\\s+135\\.23")
  expect_manual_output_match(res, "R-squared\\s+=\\s+0\\.6299")
  expect_manual_output_match(res, "(1\\.female|1)\\s+5735\\.113\\s+4987\\.433\\s+1\\.15\\s+0\\.251\\s+-\\s*4056\\.65\\s+15526\\.88")
  expect_manual_output_match(res, "priorexp\\s+1042\\.845\\s+82\\.62092\\s+12\\.62\\s+0\\.000\\s+880\\.6366\\s+1205\\.054")
  expect_manual_output_match(res, "salfac\\s+33601\\.3\\s+2531\\.61\\s+13\\.27\\s+0\\.000\\s+28631\\.02\\s+38571\\.58")
  expect_manual_output_match(res, "(1\\.female#c\\.priorexp|1)\\s+-\\s*662\\.7972\\s+159\\.6171\\s+-4\\.15\\s+0\\.000\\s+-\\s*976\\.1715\\s+-\\s*349\\.4228")
  expect_manual_output_match(res, "(1\\.female#c\\.yrrank|1)\\s+-\\s*447\\.8621\\s+218\\.8695\\s+-2\\.05\\s+0\\.041\\s+-\\s*877\\.5659\\s+-\\s*18\\.15833")

  expect_manual_output_match(res, "chi2\\(1\\)\\s+=\\s+11\\.80")
  expect_manual_output_match(res, "Prob > chi2 = 0\\.0006")

  expect_manual_output_match(res, "Two-step GLS estimation")
  expect_manual_output_match(res, "Wald chi2\\(9\\)\\s+=\\s+1270\\.02")
  expect_manual_output_match(res, "(1\\.female|1)\\s+5735\\.113\\s+4459\\.648\\s+1\\.29\\s+0\\.198\\s+-\\s*3005\\.635\\s+14475\\.86")
  expect_manual_output_match(res, "priorexp\\s+1042\\.845\\s+89\\.0886\\s+11\\.71\\s+0\\.000\\s+868\\.2348\\s+1217\\.456")
  expect_manual_output_match(res, "yrrank\\s+-\\s*47\\.80904\\s+107\\.6765\\s+-0\\.44\\s+0\\.657\\s+-\\s*258\\.8511\\s+163\\.233")
  expect_manual_output_match(res, "yrbg\\s+1009\\.12\\s+81\\.4276\\s+12\\.39\\s+0\\.000\\s+849\\.5253\\s+1168\\.716")
  expect_manual_output_match(res, "salfac\\s+33601\\.3\\s+2729\\.788\\s+12\\.31\\s+0\\.000\\s+28251\\.01\\s+38951\\.59")
  expect_manual_output_match(res, "(1\\.female#c\\.priorexp|1)\\s+-\\s*662\\.7972\\s+142\\.2286\\s+-4\\.66\\s+0\\.000\\s+-\\s*941\\.5601\\s+-\\s*384\\.0342")
  expect_manual_output_match(res, "(1\\.female#c\\.yrrank|1)\\s+-\\s*447\\.8621\\s+191\\.2937\\s+-2\\.34\\s+0\\.019\\s+-\\s*822\\.7908\\s+-\\s*72\\.93342")
  expect_manual_output_match(res, "(1\\.female#c\\.yrbg|1)\\s+115\\.4784\\s+138\\.9659\\s+0\\.83\\s+0\\.406\\s+-\\s*156\\.8898\\s+387\\.8467")
  expect_manual_output_match(res, "(1\\.female#c\\.salfac|1)\\s+-\\s*7618\\.157\\s+4544\\.735\\s+-1\\.68\\s+0\\.094\\s+-\\s*16525\\.67\\s+1289\\.359")

  expect_manual_output_match(res, "lnsigma2")
  expect_manual_output_match(res, "(1\\.female|1)\\s+-\\s*\\.5676939\\s+\\.1808783\\s+-3\\.14\\s+0\\.002\\s+-\\s*\\.922208[89]\\s+-\\s*\\.2131789")
  # Exact Harvey bias -(digamma(0.5)+ln(2))=1.2703628 vs Stata's 4-decimal 1.2704.
  expect_manual_output_match(res, "_cons\\s+17\\.9087[59]\\s+\\.0982708\\s+182\\.24\\s+0\\.000\\s+17\\.7161[58]\\s+18\\.101(36|4)")
  expect_manual_output_match(res, "Wald test of lnsigma2=0: chi2\\(1\\) = 9\\.85\\s+Prob > chi2 = 0\\.0017")

  expect_manual_output_match(res, "\\( 1\\)\\s+\\[salary\\]priorexp \\+ \\[salary\\]1\\.female#c\\.priorexp = 0")
  expect_manual_output_match(res, "\\(1\\)\\s+380\\.0481\\s+110\\.8702\\s+3\\.43\\s+0\\.001\\s+162\\.7465\\s+597\\.3497")
  expect_manual_output_match(res, "\\( 1\\)\\s+\\[salary\\]yrrank \\+ \\[salary\\]1\\.female#c\\.yrrank = 0")
  expect_manual_output_match(res, "\\(1\\)\\s+-\\s*495\\.6711\\s+158\\.1108\\s+-3\\.13\\s+0\\.002\\s+-\\s*805\\.5627\\s+-\\s*185\\.7796")
})

test_that("hetregress: R oracle reproduces Harvey two-step coefficients and variance slope", {
  s <- as.data.frame(haven::read_dta(manual_data_path("salary")))
  fit_ols <- lm(salary ~ female * (priorexp + yrrank + yrbg + salfac), data = s)
  expect_equal(
    unname(coef(fit_ols)),
    c(2137.71786, 5735.11338, 1042.84523, -47.80904, 1009.12049,
      33601.30016, -662.79715, -447.86209, 115.47844, -7618.15710),
    tolerance = 2e-4
  )
  e <- resid(fit_ols)
  zfit <- lm(log(e^2) ~ female, data = s)
  expect_equal(unname(coef(zfit)["female"]), -0.5676939, tolerance = 5e-6)
  w <- 1 / exp(predict(zfit))
  fit_gls <- lm(
    salary ~ female * (priorexp + yrrank + yrbg + salfac),
    data = s, weights = w
  )
  expect_equal(unname(coef(fit_gls)), unname(coef(fit_ols)), tolerance = 5e-6)
})
