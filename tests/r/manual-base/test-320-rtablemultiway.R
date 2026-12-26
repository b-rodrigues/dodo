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
#   table (agegrp) (hlthstat) (sex), statistic(percent, across(hlthstat))
#   table (agegrp) (hlthstat) (sex), statistic(percent, across(hlthstat)) totals(sex#agegrp sex#hlthstat sex)
#   table (sex agegrp) (hlthstat) (result), statistic(percent, across(hlthstat)) statistic(frequency) totals(sex#agegrp)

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

test_that("tablemultiway: separate tables by sex", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (agegrp) (hlthstat) (sex), statistic(percent, across(hlthstat))"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Sex\\s*=\\s*Male\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+39\\.61\\s+32\\.71\\s+20\\.97\\s+5\\.82\\s+0\\.90\\s+100\\.00")
  expect_manual_output_match(res, "30-\\s*39\\s+36\\.88\\s+29\\.61\\s+26\\.10\\s+5\\.84\\s+1\\.56\\s+100\\.00")
  expect_manual_output_match(res, "40-\\s*49\\s+28\\.03\\s+25\\.90\\s+29\\.51\\s+12\\.30\\s+4\\.26\\s+100\\.00")
  expect_manual_output_match(res, "50-\\s*59\\s+17\\.80\\s+21\\.30\\s+35\\.11\\s+15\\.97\\s+9\\.82\\s+100\\.00")
  expect_manual_output_match(res, "60-\\s*69\\s+13\\.33\\s+19\\.56\\s+28\\.94\\s+23\\.00\\s+15\\.16\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+14\\.77\\s+14\\.99\\s+26\\.62\\s+28\\.41\\s+15\\.21\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+25\\.50\\s+24\\.71\\s+27\\.30\\s+14\\.71\\s+7\\.78\\s+100\\.00")
  expect_manual_output_match(res, "^\\s*Sex\\s*=\\s*Female\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+32\\.39\\s+34\\.55\\s+24\\.92\\s+6\\.98\\s+1\\.16\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+10\\.78\\s+19\\.14\\s+26\\.39\\s+30\\.48\\s+13\\.20\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+21\\.29\\s+25\\.40\\s+29\\.45\\s+17\\.47\\s+6\\.40\\s+100\\.00")
  expect_manual_output_match(res, "^\\s*Sex\\s*=\\s*Total\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+35\\.86\\s+33\\.66\\s+23\\.02\\s+6\\.42\\s+1\\.03\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+12\\.59\\s+17\\.26\\s+26\\.50\\s+29\\.54\\s+14\\.11\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+23\\.29\\s+25\\.07\\s+28\\.43\\s+16\\.16\\s+7\\.05\\s+100\\.00")
})

test_that("tablemultiway: separate tables by sex with specified totals", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (agegrp) (hlthstat) (sex), statistic(percent, across(hlthstat)) totals(sex#agegrp sex#hlthstat sex)"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Sex\\s*=\\s*Male\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+39\\.61\\s+32\\.71\\s+20\\.97\\s+5\\.82\\s+0\\.90\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+14\\.77\\s+14\\.99\\s+26\\.62\\s+28\\.41\\s+15\\.21\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+25\\.50\\s+24\\.71\\s+27\\.30\\s+14\\.71\\s+7\\.78\\s+100\\.00")
  expect_manual_output_match(res, "^\\s*Sex\\s*=\\s*Female\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+32\\.39\\s+34\\.55\\s+24\\.92\\s+6\\.98\\s+1\\.16\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+10\\.78\\s+19\\.14\\s+26\\.39\\s+30\\.48\\s+13\\.20\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+21\\.29\\s+25\\.40\\s+29\\.45\\s+17\\.47\\s+6\\.40\\s+100\\.00")
  expect_false(any(grepl("^\\s*Sex\\s*=\\s*Total\\s*$", res$lines, perl = TRUE)))
})

test_that("tablemultiway: separate tables by result", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table (sex agegrp) (hlthstat) (result), statistic(percent, across(hlthstat)) statistic(frequency) totals(sex#agegrp)"
    ),
    data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Percent\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+39\\.61\\s+32\\.71\\s+20\\.97\\s+5\\.82\\s+0\\.90\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+14\\.77\\s+14\\.99\\s+26\\.62\\s+28\\.41\\s+15\\.21\\s+100\\.00")
  expect_manual_output_match(res, "20-\\s*29\\s+32\\.39\\s+34\\.55\\s+24\\.92\\s+6\\.98\\s+1\\.16\\s+100\\.00")
  expect_manual_output_match(res, "70\\+\\s+10\\.78\\s+19\\.14\\s+26\\.39\\s+30\\.48\\s+13\\.20\\s+100\\.00")
  expect_manual_output_match(res, "^\\s*Frequency\\s*$")
  expect_manual_output_match(res, "20-\\s*29\\s+442\\s+365\\s+234\\s+65\\s+10\\s+1,116")
  expect_manual_output_match(res, "30-\\s*39\\s+284\\s+228\\s+201\\s+45\\s+12\\s+770")
  expect_manual_output_match(res, "40-\\s*49\\s+171\\s+158\\s+180\\s+75\\s+26\\s+610")
  expect_manual_output_match(res, "50-\\s*59\\s+107\\s+128\\s+211\\s+96\\s+59\\s+601")
  expect_manual_output_match(res, "60-\\s*69\\s+182\\s+267\\s+395\\s+314\\s+207\\s+1,365")
  expect_manual_output_match(res, "70\\+\\s+66\\s+67\\s+119\\s+127\\s+68\\s+447")
  expect_manual_output_match(res, "20-\\s*29\\s+390\\s+416\\s+300\\s+84\\s+14\\s+1,204")
  expect_manual_output_match(res, "30-\\s*39\\s+253\\s+261\\s+239\\s+79\\s+18\\s+850")
  expect_manual_output_match(res, "40-\\s*49\\s+176\\s+152\\s+193\\s+103\\s+35\\s+659")
  expect_manual_output_match(res, "50-\\s*59\\s+118\\s+144\\s+230\\s+139\\s+57\\s+688")
  expect_manual_output_match(res, "60-\\s*69\\s+160\\s+302\\s+494\\s+379\\s+152\\s+1,487")
  expect_manual_output_match(res, "70\\+\\s+58\\s+103\\s+142\\s+164\\s+71\\s+538")
})

