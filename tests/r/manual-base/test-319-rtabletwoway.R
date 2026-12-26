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
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region) sformat("%s%%" percent)
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region) sformat("%s%%" percent) style(table-tab2)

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

test_that("tabletwoway: sformat percent sign", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region) sformat(\"%s%%\" percent)"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Frequency\\s+562\\s+730\\s+546\\s+569")
  expect_manual_output_match(res, "Percent\\s+26\\.95%\\s+26\\.33%\\s+19\\.14%\\s+21\\.68%")
  expect_manual_output_match(res, "Frequency\\s+558\\s+721\\s+651\\s+661")
  expect_manual_output_match(res, "Percent\\s+26\\.76%\\s+26\\.01%\\s+22\\.82%\\s+25\\.18%")
  expect_manual_output_match(res, "Frequency\\s+631\\s+735\\s+807\\s+765")
  expect_manual_output_match(res, "Percent\\s+30\\.26%\\s+26\\.52%\\s+28\\.29%\\s+29\\.14%")
  expect_manual_output_match(res, "Frequency\\s+257\\s+419\\s+532\\s+462")
  expect_manual_output_match(res, "Percent\\s+12\\.33%\\s+15\\.12%\\s+18\\.65%\\s+17\\.60%")
  expect_manual_output_match(res, "Frequency\\s+77\\s+167\\s+317\\s+168")
  expect_manual_output_match(res, "Percent\\s+3\\.69%\\s+6\\.02%\\s+11\\.11%\\s+6\\.40%")
  expect_manual_output_match(res, "Frequency\\s+2,085\\s+2,772\\s+2,853\\s+2,625")
  expect_manual_output_match(res, "Percent\\s+100\\.00%\\s+100\\.00%\\s+100\\.00%\\s+100\\.00%")
})

test_that("tabletwoway: sformat percent sign with style(table-tab2)", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region) sformat(\"%s%%\" percent) style(table-tab2)"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Excellent\\s+562\\s+730\\s+546\\s+569\\s*$")
  expect_manual_output_match(res, "^\\s*26\\.95%\\s+26\\.33%\\s+19\\.14%\\s+21\\.68%\\s*$")
  expect_manual_output_match(res, "^\\s*Very good\\s+558\\s+721\\s+651\\s+661\\s*$")
  expect_manual_output_match(res, "^\\s*26\\.76%\\s+26\\.01%\\s+22\\.82%\\s+25\\.18%\\s*$")
  expect_manual_output_match(res, "^\\s*Good\\s+631\\s+735\\s+807\\s+765\\s*$")
  expect_manual_output_match(res, "^\\s*30\\.26%\\s+26\\.52%\\s+28\\.29%\\s+29\\.14%\\s*$")
  expect_manual_output_match(res, "^\\s*Fair\\s+257\\s+419\\s+532\\s+462\\s*$")
  expect_manual_output_match(res, "^\\s*12\\.33%\\s+15\\.12%\\s+18\\.65%\\s+17\\.60%\\s*$")
  expect_manual_output_match(res, "^\\s*Poor\\s+77\\s+167\\s+317\\s+168\\s*$")
  expect_manual_output_match(res, "^\\s*3\\.69%\\s+6\\.02%\\s+11\\.11%\\s+6\\.40%\\s*$")
  expect_manual_output_match(res, "^\\s*Total\\s+2,085\\s+2,772\\s+2,853\\s+2,625\\s*$")
  expect_manual_output_match(res, "^\\s*100\\.00%\\s+100\\.00%\\s+100\\.00%\\s+100\\.00%\\s*$")
  expect_false(any(grepl("^\\s*Frequency\\b", res$lines, perl = TRUE)))
  expect_false(any(grepl("^\\s*Percent\\b", res$lines, perl = TRUE)))
})

