# Stata 19 Base Reference Manual — proportionpostestimation
# https://www.stata.com/manuals/rproportionpostestimation.pdf
#
# Example 1:
#   use "auto.dta"
#   proportion rep78, over(foreign)
#   test 4.rep78@0.foreign=4.rep78@1.foreign
#
# Example 2:
#   generate highprice = price>5000
#   proportion highprice, over(foreign)
#   nlcom OR: (_b[1.highprice@1.foreign]/_b[0.highprice@1.foreign])/(_b[1.highprice@0.foreign]/_b[0.highprice@0.foreign])
#   logistic highprice foreign

test_that("proportionpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "proportion rep78, over(foreign)",
      "test 4.rep78@0.foreign=4.rep78@1.foreign",
      "generate highprice = price>5000",
      "proportion highprice, over(foreign)",
      "nlcom OR: (_b[1.highprice@1.foreign]/_b[0.highprice@1.foreign])/(_b[1.highprice@0.foreign]/_b[0.highprice@0.foreign])",
      'display "NLCOM_OR=" %12.7f el(r(b),1,1)',
      'display "NLCOM_SE=" %12.7f sqrt(el(r(V),1,1))',
      "logistic highprice foreign",
      'display "LOG_OR=" %12.7f exp(_b[foreign])',
      'display "LOG_SE=" %12.7f (exp(_b[foreign])*_se[foreign])'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s+1,\\s+68\\)\\s+=\\s+3\\.92")
  expect_manual_output_match(res, "Prob > F =\\s+0\\.0518")
  expect_manual_output_match(res, "Proportion estimation\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "0 Domestic\\s+\\.5576923\\s+\\.0688744\\s+\\.4195373\\s+\\.6874611")
  expect_manual_output_match(res, "0 Foreign\\s+\\.3636364\\s+\\.1025593\\s+\\.191094\\s+\\.5802222")
  expect_manual_output_match(res, "1 Domestic\\s+\\.4423077\\s+\\.0688744\\s+\\.3125389\\s+\\.5804627")
  expect_manual_output_match(res, "1 Foreign\\s+\\.6363636\\s+\\.1025593\\s+\\.4197778\\s+\\.808906")
  expect_manual_output_match(res, "OR\\s+2\\.206522\\s+1\\.155825\\s+1\\.91\\s+0\\.056\\s+-\\.0588533\\s+4\\.471897")

  # The manual cites `logistic highprice foreign` without printing its table;
  # reference values come from R glm(highprice ~ foreign, binomial()) on auto.dta.
  expect_manual_output_match(res, "Logistic regression\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "LR chi2\\(1\\)\\s*=\\s*2\\.35")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.1252")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-50\\.117326\\s+Pseudo R2\\s*=\\s*0\\.0229")
  # 1e-7 last-digit rounding on lower CI bound (.7903692 vs .7903693)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(2.206522, 1.155825, 1.51, 0.131, 0.7903693, 6.16008), tol = c(1e-6, 1e-6, 0.01, 0.001, 1e-6, 1e-5))
  expect_manual_output_match(res, "_cons\\s+\\.7931034\\s+\\.2214464\\s+-0\\.83\\s+0\\.406\\s+\\.4588403\\s+1\\.370876")
  expect_equal(manual_num(res, "NLCOM_OR"), manual_num(res, "LOG_OR"), tolerance = 1e-6)
  expect_equal(manual_num(res, "NLCOM_SE"), manual_num(res, "LOG_SE"), tolerance = 1e-6)
  expect_equal(manual_num(res, "LOG_OR"), 2.2065217, tolerance = 1e-6)
  expect_equal(manual_num(res, "LOG_SE"), 1.1558248, tolerance = 1e-6)
})

