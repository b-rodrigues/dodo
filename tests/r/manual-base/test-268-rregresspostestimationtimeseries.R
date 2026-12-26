# Stata 19 Base Reference Manual — regresspostestimationtimeseries
# https://www.stata.com/manuals/rregresspostestimationtimeseries.pdf
#
#   use "klein.dta", clear
#   tsset yr
#   regress consump wagegovt
#   estat dwatson
#   estat durbinalt, small
#   estat bgodfrey, small
#   regress consump wagegovt L.consump L2.consump
#   estat durbinalt, small lags(1/2)
#   estat bgodfrey, small lags(1/2)

test_that("regresspostestimationtimeseries: manual example output", {
  res <- run_manual_example(
    c(
      'use "klein.dta", clear',
      "tsset yr",
      "regress consump wagegovt",
      "estat dwatson",
      "estat durbinalt, small",
      "estat bgodfrey, small",
      "regress consump wagegovt L.consump L2.consump",
      "estat durbinalt, small lags(1/2)",
      "estat bgodfrey, small lags(1/2)"
    ),
    data = c("klein")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+532\\.567711\\s+1\\s+532\\.567711\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0004")
  expect_manual_output_match(res, "Residual\\s+601\\.207167\\s+20\\s+30\\.0603584\\s+R-squared\\s+=\\s+0\\.4697")
  expect_manual_output_match(res, "Durbin-Watson\\s+d-statistic\\(\\s*2,\\s*22\\s*\\)\\s*=\\s*\\.3217998")
  expect_manual_output_match(res, "1\\s+35\\.035\\s+\\(\\s*1,\\s*19\\s*\\)\\s+0\\.0000")
  expect_manual_output_match(res, "1\\s+14\\.264\\s+\\(\\s*1,\\s*19\\s*\\)\\s+0\\.0013")
  expect_manual_output_match(res, "Model\\s+702\\.660311\\s+3\\s+234\\.220104\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "L1\\.\\s+1\\.420536\\s+\\.197024\\s+7\\.21\\s+0\\.000")
  expect_manual_output_match(res, "L2\\.\\s+-\\.650888\\s+\\.1933351\\s+-3\\.37\\s+0\\.004")
  expect_manual_output_match(res, "1\\s+0\\.080\\s+\\(\\s*1,\\s*15\\s*\\)\\s+0\\.7805")
  expect_manual_output_match(res, "2\\s+0\\.260\\s+\\(\\s*2,\\s*14\\s*\\)\\s+0\\.7750")
  expect_manual_output_match(res, "1\\s+0\\.107\\s+\\(\\s*1,\\s*15\\s*\\)\\s+0\\.7484")
  expect_manual_output_match(res, "2\\s+0\\.358\\s+\\(\\s*2,\\s*14\\s*\\)\\s+0\\.7056")
})
