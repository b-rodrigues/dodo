# Stata 19 Base Reference Manual — heckman
# https://www.stata.com/manuals/rheckman.pdf
#
# Example 1 fits the maximum-likelihood Heckman selection model on womenwk.dta:
#   heckman wage educ age, select(married children educ age)
#
# Example 2 adds clustered robust standard errors:
#   heckman wage educ age, select(married children educ age) vce(cluster county)
#
# Example 3 compares Heckman's two-step estimator and a nonconverging simulated
# selection model on twopart.dta:
#   heckman wage educ age, select(married children educ age) twostep
#   heckman yt x1 x2 x3, select(z1 z2) nonrtol

test_that("heckman: manual example 1 maximum-likelihood selection model", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_SIGMA=" e(sigma)',
      'display "E_LAMBDA=" e(lambda)',
      'display "E_LL=" e(ll)'
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Heckman selection model\\s+Number of obs\\s+=\\s+2,000")
  expect_manual_output_match(res, "\\(regression model with sample selection\\)\\s+Selected\\s+=\\s+1,343")
  expect_manual_output_match(res, "Nonselected =\\s+657")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+508\\.44")
  expect_manual_output_match(res, "Log likelihood = -5178\\.304\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "education\\s+\\.9899537\\s+\\.0532565\\s+18\\.59\\s+0\\.000\\s+\\.8855729\\s+1\\.094334")
  expect_manual_output_match(res, "age\\s+\\.2131294\\s+\\.0206031\\s+10\\.34\\s+0\\.000\\s+\\.1727481\\s+\\.2535108")
  expect_manual_output_match(res, "_cons\\s+\\.4857752\\s+1\\.077037\\s+0\\.45\\s+0\\.652\\s+-\\s*1\\.625179\\s+2\\.59673")
  expect_manual_output_match(res, "married\\s+\\.4451721\\s+\\.0673954\\s+6\\.61\\s+0\\.000\\s+\\.3130794\\s+\\.5772647")
  expect_manual_output_match(res, "children\\s+\\.4387068\\s+\\.0277828\\s+15\\.79\\s+0\\.000\\s+\\.3842534\\s+\\.4931601")
  expect_manual_output_match(res, "education\\s+\\.0557318\\s+\\.0107349\\s+5\\.19\\s+0\\.000\\s+\\.0346917\\s+\\.0767718")
  expect_manual_output_match(res, "age\\s+\\.0365098\\s+\\.0041533\\s+8\\.79\\s+0\\.000\\s+\\.0283694\\s+\\.0446502")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.491015\\s+\\.1893402\\s+-13\\.16\\s+0\\.000\\s+-\\s*2\\.862115\\s+-\\s*2\\.119915")
  expect_manual_output_match(res, "/athrho\\s+\\.8742086\\s+\\.1014225\\s+8\\.62\\s+0\\.000\\s+\\.6754241\\s+1\\.072993")
  expect_manual_output_match(res, "/lnsigma\\s+1\\.792559\\s+\\.027598\\s+64\\.95\\s+0\\.000\\s+1\\.738468\\s+1\\.84665")
  expect_manual_output_match(res, "rho\\s+\\.7035061\\s+\\.0512264\\s+\\.5885365\\s+\\.7905862")
  expect_manual_output_match(res, "sigma\\s+6\\.004797\\s+\\.1657202\\s+5\\.68862\\s+6\\.338548")
  expect_manual_output_match(res, "lambda\\s+4\\.224412\\s+\\.3992265\\s+3\\.441942\\s+5\\.006881")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 61\\.20\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 2000)
  expect_equal(manual_num(res, "E_NSEL"), 1343)
  expect_equal(manual_num(res, "E_NNONSEL"), 657)
  expect_equal(manual_num(res, "E_RHO"), 0.7035061, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_SIGMA"), 6.004797, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_LAMBDA"), 4.224412, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_LL"), -5178.304, tolerance = 5e-4)
})

test_that("heckman: manual example 2 clustered robust standard errors", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age) vce(cluster county)"
    ),
    data = "womenwk"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Log pseudolikelihood = -5178\\.304")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 10 clusters in county\\)")
  expect_manual_output_match(res, "education\\s+\\.9899537\\s+\\.0600061\\s+16\\.50\\s+0\\.000\\s+\\.8723438\\s+1\\.107564")
  expect_manual_output_match(res, "age\\s+\\.2131294\\s+\\.020995\\s+10\\.15\\s+0\\.000\\s+\\.17198\\s+\\.2542789")
  expect_manual_output_match(res, "married\\s+\\.4451721\\s+\\.0731472\\s+6\\.09\\s+0\\.000\\s+\\.3018062\\s+\\.5885379")
  expect_manual_output_match(res, "rho\\s+\\.7035061\\s+\\.0708796\\s+\\.5364513\\s+\\.817508")
  expect_manual_output_match(res, "lambda\\s+4\\.224412\\s+\\.5186709\\s+3\\.207835\\s+5\\.240988")
  expect_manual_output_match(res, "Wald test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 38\\.81\\s+Prob > chi2 = 0\\.0000")
})

test_that("heckman: manual example 3 two-step estimator and simulated model", {
  res <- run_manual_example(
    c(
      'use "womenwk.dta", clear',
      "heckman wage educ age, select(married children educ age) twostep",
      'display "E_METHOD=" e(method)',
      'display "E_RHO=" e(rho)',
      'display "E_SIGMA=" e(sigma)',
      'display "E_LAMBDA=" e(lambda)',
      'use "twopart.dta", clear',
      "heckman yt x1 x2 x3, select(z1 z2) nonrtol"
    ),
    data = c("womenwk", "twopart")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Heckman selection model -- two-step estimates\\s+Number of obs\\s+=\\s+2,000")
  expect_manual_output_match(res, "Selected\\s+=\\s+1,343")
  expect_manual_output_match(res, "Nonselected =\\s+657")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+442\\.54")

  expect_manual_output_match(res, "education\\s+\\.9825259\\s+\\.0538821\\s+18\\.23\\s+0\\.000\\s+\\.8769189\\s+1\\.088133")
  expect_manual_output_match(res, "age\\s+\\.2118695\\s+\\.0220511\\s+9\\.61\\s+0\\.000\\s+\\.1686502\\s+\\.2550888")
  expect_manual_output_match(res, "_cons\\s+\\.7340391\\s+1\\.248331\\s+0\\.59\\s+0\\.557\\s+-\\s*1\\.712645\\s+3\\.180723")
  expect_manual_output_match(res, "married\\s+\\.4308575\\s+\\.074208\\s+5\\.81\\s+0\\.000\\s+\\.2854125\\s+\\.5763025")
  expect_manual_output_match(res, "children\\s+\\.4473249\\s+\\.0287417\\s+15\\.56\\s+0\\.000\\s+\\.3909922\\s+\\.5036576")
  expect_manual_output_match(res, "education\\s+\\.0583645\\s+\\.0109742\\s+5\\.32\\s+0\\.000\\s+\\.0368555\\s+\\.0798735")
  expect_manual_output_match(res, "age\\s+\\.0347211\\s+\\.0042293\\s+8\\.21\\s+0\\.000\\s+\\.0264318\\s+\\.0430105")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.467365\\s+\\.1925635\\s+-12\\.81\\s+0\\.000\\s+-\\s*2\\.844782\\s+-\\s*2\\.089948")
  expect_manual_output_match(res, "/mills")
  expect_manual_output_match(res, "lambda\\s+4\\.001615\\s+\\.6065388\\s+6\\.60\\s+0\\.000\\s+2\\.812821\\s+5\\.19041")
  expect_manual_output_match(res, "rho\\s+0\\.67284")
  expect_manual_output_match(res, "sigma\\s+5\\.9473529")

  expect_manual_output_match(res, "Heckman selection model\\s+Number of obs\\s+=\\s+150")
  expect_manual_output_match(res, "Selected\\s+=\\s+63")
  expect_manual_output_match(res, "Nonselected =\\s+87")
  expect_manual_output_match(res, "Log likelihood = -104\\.0825")
  expect_manual_output_match(res, "x1\\s+\\.8974192\\s+\\.0002164\\s+4146\\.52\\s+0\\.000\\s+\\.896995\\s+\\.8978434")
  expect_manual_output_match(res, "x2\\s+-\\s*2\\.525303\\s+\\.0001244\\s+-2\\.0e\\+04\\s+0\\.000\\s+-\\s*2\\.525546\\s+-\\s*2\\.525059")
  expect_manual_output_match(res, "x3\\s+2\\.855786\\s+\\.0002695\\s+1\\.1e\\+04\\s+0\\.000\\s+2\\.855258\\s+2\\.856314")

  expect_equal(manual_num(res, "E_RHO"), 0.67284, tolerance = 5e-6)
  expect_equal(manual_num(res, "E_SIGMA"), 5.9473529, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_LAMBDA"), 4.001615, tolerance = 5e-7)
})

test_that("heckman: R oracle reproduces Heckman two-step estimates", {
  d <- as.data.frame(haven::read_dta(manual_data_path("womenwk")))
  d$work <- as.integer(!is.na(d$wage))
  fit_sel <- glm(work ~ married + children + education + age,
                 data = d, family = binomial(link = "probit"))
  expect_equal(
    unname(coef(fit_sel)),
    c(-2.467365, 0.4308575, 0.4473249, 0.0583645, 0.0347211),
    tolerance = 5e-6
  )
  d$mills <- dnorm(predict(fit_sel)) / pnorm(predict(fit_sel))
  obs <- d[!is.na(d$wage), ]
  expect_equal(nrow(obs), 1343)
  fit_out <- lm(wage ~ education + age + mills, data = obs)
  expect_equal(
    unname(coef(fit_out)),
    c(0.7340391, 0.9825259, 0.2118695, 4.001615),
    tolerance = 5e-6
  )
})
