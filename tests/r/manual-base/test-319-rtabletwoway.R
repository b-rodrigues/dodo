# Stata 19 Base Reference Manual — tabletwoway
# https://www.stata.com/manuals/rtabletwoway.pdf
#
#   use "nhanes2l.dta"
#   table hlthstat region
#   table hlthstat region, missing
#   table hlthstat region, missing zerocounts
#   table hlthstat region, statistic(percent)
#   table hlthstat region, statistic(percent, across(region))
#   table hlthstat region, statistic(percent, across(hlthstat))
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat))
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) nototals
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region)

test_that("tabletwoway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table hlthstat region",
      "table hlthstat region, missing",
      "table hlthstat region, missing zerocounts",
      "table hlthstat region, statistic(percent)",
      "table hlthstat region, statistic(percent, across(region))",
      "table hlthstat region, statistic(percent, across(hlthstat))",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat))",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) nototals",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region)"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Excellent\\s+562\\s+730\\s+546\\s+569\\s+2,407")
  expect_manual_output_match(res, "Very good\\s+558\\s+721\\s+651\\s+661\\s+2,591")
  expect_manual_output_match(res, "Good\\s+631\\s+735\\s+807\\s+765\\s+2,938")
  expect_manual_output_match(res, "Fair\\s+257\\s+419\\s+532\\s+462\\s+1,670")
  expect_manual_output_match(res, "Poor\\s+77\\s+167\\s+317\\s+168\\s+729")
  expect_manual_output_match(res, "Total\\s+2,085\\s+2,772\\s+2,853\\s+2,625\\s+10,335")
  expect_manual_output_match(res, "Blank but applicable\\s+10\\s+1\\s+0\\s+3\\s+14")
  expect_manual_output_match(res, "Total\\s+2,096\\s+2,774\\s+2,853\\s+2,628\\s+10,351")
  expect_manual_output_match(res, "Excellent\\s+5\\.44\\s+7\\.06\\s+5\\.28\\s+5\\.51\\s+23\\.29")
  expect_manual_output_match(res, "Total\\s+20\\.17\\s+26\\.82\\s+27\\.61\\s+25\\.40\\s+100\\.00")
  expect_manual_output_match(res, "Excellent\\s+23\\.35\\s+30\\.33\\s+22\\.68\\s+23\\.64\\s+100\\.00")
  expect_manual_output_match(res, "Poor\\s+10\\.56\\s+22\\.91\\s+43\\.48\\s+23\\.05\\s+100\\.00")
  expect_manual_output_match(res, "Excellent\\s+26\\.95\\s+26\\.33\\s+19\\.14\\s+21\\.68\\s+23\\.29")
  expect_manual_output_match(res, "Poor\\s+3\\.69\\s+6\\.02\\s+11\\.11\\s+6\\.40\\s+7\\.05")
})

