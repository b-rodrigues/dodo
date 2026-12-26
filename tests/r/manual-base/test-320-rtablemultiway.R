# Stata 19 Base Reference Manual — tablemultiway
# https://www.stata.com/manuals/rtablemultiway.pdf
#
#   use "nhanes2l.dta"
#   label define yesno 0 "No" 1 "Yes"
#   label values highbp diabetes heartatk yesno
#   label variable diabetes "Diabetes"
#   table (agegrp) (sex highbp), nototals
#   table (agegrp) (sex highbp), nototals statistic(percent, across(highbp))
#   table (agegrp) (sex highbp), nototals statistic(percent, across(highbp#sex))
#   table (agegrp) (highbp sex), nototals statistic(percent, across(highbp))
#   collect layout (agegrp) (highbp[1]#sex)
#   table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes))
#   quietly: table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes)) name(table1)
#   quietly: table (sex agegrp) (highbp), nototals statistic(percent, across(highbp)) name(table1) append
#   quietly: table (sex agegrp) (heartatk), nototals statistic(percent, across(heartatk)) name(table1) append
#   collect layout (sex#agegrp) (diabetes highbp heartatk)

test_that("tablemultiway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label values highbp diabetes heartatk yesno",
      "label variable diabetes \"Diabetes\"",
      "table (agegrp) (sex highbp), nototals",
      "table (agegrp) (sex highbp), nototals statistic(percent, across(highbp))",
      "table (agegrp) (sex highbp), nototals statistic(percent, across(highbp#sex))",
      "table (agegrp) (highbp sex), nototals statistic(percent, across(highbp))",
      "collect layout (agegrp) (highbp[1]#sex)",
      "table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes))",
      "quietly: table (sex agegrp) (diabetes), nototals statistic(percent, across(diabetes)) name(table1)",
      "quietly: table (sex agegrp) (highbp), nototals statistic(percent, across(highbp)) name(table1) append",
      "quietly: table (sex agegrp) (heartatk), nototals statistic(percent, across(heartatk)) name(table1) append",
      "collect layout (sex#agegrp) (diabetes highbp heartatk)"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "20-\\s*29\\s+825\\s+291\\s+1,103\\s+101")
  expect_manual_output_match(res, "70\\+\\s+147\\s+301\\s+180\\s+358")
  expect_manual_output_match(res, "20-\\s*29\\s+73\\.92\\s+26\\.08\\s+91\\.61\\s+8\\.39")
  expect_manual_output_match(res, "70\\+\\s+32\\.81\\s+67\\.19\\s+33\\.46\\s+66\\.54")
  expect_manual_output_match(res, "20-\\s*29\\s+35\\.56\\s+12\\.54\\s+47\\.54\\s+4\\.35")
  expect_manual_output_match(res, "Table\\s+1:\\s+7\\s+x\\s+2")
  expect_manual_output_match(res, "20-\\s*29\\s+26\\.07527\\s+8\\.388704")
  expect_manual_output_match(res, "70\\+\\s+67\\.1875\\s+66\\.54275")
  expect_manual_output_match(res, "20-\\s*29\\s+99\\.64\\s+0\\.36")
  expect_manual_output_match(res, "70\\+\\s+89\\.03\\s+10\\.97")
  expect_manual_output_match(res, "Table\\s+1:\\s+17\\s+x\\s+6")
  expect_manual_output_match(res, "20-\\s*29\\s+99\\.64\\s+0\\.36\\s+73\\.92\\s+26\\.08\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+89\\.03\\s+10\\.97\\s+33\\.46\\s+66\\.54\\s+92\\.01\\s+7\\.99")
})

