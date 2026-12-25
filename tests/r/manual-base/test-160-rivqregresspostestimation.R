# Stata 19 Base Reference Manual — ivqregress postestimation
# https://www.stata.com/manuals/rivqregresspostestimation.pdf
#
# Example 1 estimates the median of net financial assets when everyone does or
# does not participate in a 401(k), fixing the continuous covariates at their
# sample means:
#   ivqregress iqr assets (i.p401k = i.e401k) income age familysize
#       i.married i.ira i.pension i.ownhome educ
#   margins i.p401k, at((mean) income age familysize educ
#       married = 1 ira = 1 pension = 1 ownhome = 1)

test_that("ivqregress postestimation: manual example 1 adjusted predictions by p401k", {
  res <- run_manual_example(
    c(
      'use "assets2.dta", clear',
      "ivqregress iqr assets (i.p401k = i.e401k) income age familysize i.married i.ira i.pension i.ownhome educ",
      "margins i.p401k, at((mean) income age familysize educ married = 1 ira = 1 pension = 1 ownhome = 1)"
    ),
    data = "assets2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Adjusted predictions\\s+Number of obs = 9,913")
  expect_manual_output_match(res, "Model VCE: Robust")
  expect_manual_output_match(res, "Expression: Linear predictor, predict\\(\\)")
  expect_manual_output_match(res, "At: income\\s+=\\s+37208\\.4 \\(mean\\)")
  expect_manual_output_match(res, "age\\s+=\\s+41\\.05891 \\(mean\\)")
  expect_manual_output_match(res, "familysize\\s+=\\s+2\\.865328 \\(mean\\)")
  expect_manual_output_match(res, "married\\s+=\\s+1")
  expect_manual_output_match(res, "ira\\s+=\\s+1")
  expect_manual_output_match(res, "pension\\s+=\\s+1")
  expect_manual_output_match(res, "ownhome\\s+=\\s+1")
  expect_manual_output_match(res, "educ\\s+=\\s+13\\.20629 \\(mean\\)")

  expect_manual_output_match(res, "No\\s+23681\\.37\\s+1007\\.612\\s+23\\.50\\s+0\\.000\\s+21706\\.49\\s+25656\\.26")
  expect_manual_output_match(res, "Yes\\s+28994\\.77\\s+1123\\.076\\s+25\\.82\\s+0\\.000\\s+26793\\.58\\s+31195\\.96")
})

test_that("ivqregress postestimation: R oracle validates data moments and margin arithmetic", {
  d <- as.data.frame(haven::read_dta(manual_data_path("assets2")))
  expect_equal(nrow(d), 9913)
  expect_equal(sum(is.na(d[c("income", "age", "familysize", "educ")])), 0)

  # Covariate means printed in the manual's At: block.
  expect_equal(mean(d$income), 37208.4, tolerance = 1e-6)
  expect_equal(mean(d$age), 41.05891, tolerance = 1e-6)
  expect_equal(mean(d$familysize), 2.865328, tolerance = 1e-6)
  expect_equal(mean(d$educ), 13.20629, tolerance = 1e-6)

  # 401(k) participation and eligibility counts in the estimation sample.
  expect_equal(as.integer(table(d$p401k)), c(7319, 2594))
  expect_equal(as.integer(table(d$e401k)), c(6231, 3682))

  # Internal arithmetic of the manual's reported margins.
  no_b <- 23681.37; no_se <- 1007.612
  yes_b <- 28994.77; yes_se <- 1123.076
  expect_true(abs(no_b / no_se - 23.50) < 0.005)
  expect_true(abs(yes_b / yes_se - 25.82) < 0.005)
  z <- qnorm(0.975)
  expect_true(abs((no_b - z * no_se) - 21706.49) < 0.05)
  expect_true(abs((no_b + z * no_se) - 25656.26) < 0.05)
  expect_true(abs((yes_b - z * yes_se) - 26793.58) < 0.05)
  expect_true(abs((yes_b + z * yes_se) - 31195.96) < 0.05)

  # The Yes-No margin difference equals the ivqregress coefficient (5313.397).
  expect_true(abs((yes_b - no_b) - 5313.397) < 0.05)
})
