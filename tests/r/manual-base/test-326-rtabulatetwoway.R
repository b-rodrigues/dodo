# Stata 19 Base Reference Manual — tabulatetwoway
# https://www.stata.com/manuals/rtabulatetwoway.pdf
#
# Example 1: basic two-way tables with row, column, cell, nofreq
#   use "hiway2.dta", clear
#   tabulate spdcat rate
#   tabulate spdcat rate, row
#   tabulate spdcat rate, row column cell
#   tabulate spdcat rate, row nofreq
#
# Example 2: Pearson chi2 test
#   use "citytemp2.dta", clear
#   tabulate region agecat, chi2
#   tabulate region agecat, row nofreq chi2
#
# Example 3: all measures of association and Fisher's exact test
#   use "dose.dta", clear
#   tabulate dose function, all exact
#
# Technical note: N-way tables via by prefix
#   use "birthcat.dta", clear
#   by agecat, sort: tabulate birthcat region
#
# Example 4: weighted two-way tables (birthcat.dta carries region, agecat, pop)
#   use "birthcat.dta", clear
#   tabulate region agecat [fweight=pop]
#   tabulate region agecat [fweight=pop], nofreq row
#
# Example 5: immediate tables with tabi
#   tabi 30 18 \ 38 14
#   tabi 30 18 38 \ 13 7 22, chi2 exact
#   tabi 30 13 \ 18 7 \ 38 22, all exact col
#
# Technical note: tabi, replace
#   tabi 30 18 \ 38 14, replace
#   list
#   tabulate row col [fweight=pop], exact
#
# Convenience command: tab2
#   use "birthcat.dta", clear
#   tab2 agecat birthcat region, chi2
#
# Example 6: collect option
#   use "dose.dta", clear
#   tabulate dose function, all exact collect
#   collect dir
#   collect label list dose
#   collect label list function
#   collect layout

test_that("tabulatetwoway: manual example 1 counts, row, column, cell, nofreq, and r()", {
  res <- run_manual_example(
    c(
      'use "hiway2.dta", clear',
      "tabulate spdcat rate",
      'display "R_N=" r(N)',
      'display "R_R=" r(r)',
      'display "R_C=" r(c)',
      "tabulate spdcat rate, row",
      "tabulate spdcat rate, row column cell",
      "tabulate spdcat rate, row nofreq"
    ),
    data = c("hiway2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "40 to 50\\s+3\\s+5\\s+3\\s+11")
  expect_manual_output_match(res, "55 to 50\\s+19\\s+6\\s+1\\s+26")
  expect_manual_output_match(res, "Above 60\\s+2\\s+0\\s+0\\s+2")
  expect_manual_output_match(res, "Total\\s+24\\s+11\\s+4\\s+39")
  expect_manual_output_match(res, "40 to 50\\s+27\\.27\\s+45\\.45\\s+27\\.27\\s+100\\.00")
  expect_manual_output_match(res, "55 to 50\\s+73\\.08\\s+23\\.08\\s+3\\.85\\s+100\\.00")
  expect_manual_output_match(res, "Above 60\\s+100\\.00\\s+0\\.00\\s+0\\.00\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+61\\.54\\s+28\\.21\\s+10\\.26\\s+100\\.00")
  expect_manual_output_match(res, "Key")
  expect_manual_output_match(res, "frequency")
  expect_manual_output_match(res, "row percentage")
  expect_manual_output_match(res, "column percentage")
  expect_manual_output_match(res, "cell percentage")
  expect_manual_output_match(res, "12\\.50\\s+45\\.45\\s+75\\.00\\s+28\\.21")
  expect_manual_output_match(res, "79\\.17\\s+54\\.55\\s+25\\.00\\s+66\\.67")
  expect_manual_output_match(res, "8\\.33\\s+0\\.00\\s+0\\.00\\s+5\\.13")
  expect_manual_output_match(res, "7\\.69\\s+12\\.82\\s+7\\.69\\s+28\\.21")
  expect_manual_output_match(res, "48\\.72\\s+15\\.38\\s+2\\.56\\s+66\\.67")
  expect_manual_output_match(res, "5\\.13\\s+0\\.00\\s+0\\.00\\s+5\\.13")

  expect_equal(manual_num(res, "R_N"), 39)
  expect_equal(manual_num(res, "R_R"), 3)
  expect_equal(manual_num(res, "R_C"), 3)
})

test_that("tabulatetwoway: manual example 2 Pearson chi2 on citytemp2", {
  res <- run_manual_example(
    c(
      'use "citytemp2.dta", clear',
      "tabulate region agecat, chi2",
      'display "R_N=" r(N)',
      'display "R_R=" r(r)',
      'display "R_C=" r(c)',
      'display "R_CHI2=" %10.4f r(chi2)',
      'display "R_P=" %12.6e r(p)',
      "tabulate region agecat, row nofreq chi2"
    ),
    data = c("citytemp2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "NE\\s+46\\s+83\\s+37\\s+166")
  expect_manual_output_match(res, "N Cntrl\\s+162\\s+92\\s+30\\s+284")
  expect_manual_output_match(res, "South\\s+139\\s+68\\s+43\\s+250")
  expect_manual_output_match(res, "West\\s+160\\s+73\\s+23\\s+256")
  expect_manual_output_match(res, "Total\\s+507\\s+316\\s+133\\s+956")
  expect_manual_output_match(res, "Pearson chi2\\(6\\)\\s*=\\s*61\\.2877\\s+Pr\\s*=\\s*0\\.000")

  expect_manual_output_match(res, "NE\\s+27\\.71\\s+50\\.00\\s+22\\.29\\s+100\\.00")
  expect_manual_output_match(res, "N Cntrl\\s+57\\.04\\s+32\\.39\\s+10\\.56\\s+100\\.00")
  expect_manual_output_match(res, "South\\s+55\\.60\\s+27\\.20\\s+17\\.20\\s+100\\.00")
  expect_manual_output_match(res, "West\\s+62\\.50\\s+28\\.52\\s+8\\.98\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+53\\.03\\s+33\\.05\\s+13\\.91\\s+100\\.00")

  expect_equal(manual_num(res, "R_N"), 956)
  expect_equal(manual_num(res, "R_R"), 4)
  expect_equal(manual_num(res, "R_C"), 3)
  expect_equal(manual_num(res, "R_CHI2"), 61.2877, tolerance = 1e-4)
  expect_lt(manual_num(res, "R_P"), 1e-10)
})

test_that("tabulatetwoway: manual example 3 all association measures and exact test", {
  res <- run_manual_example(
    c(
      'use "dose.dta", clear',
      "tabulate dose function, all exact",
      'display "R_N=" r(N)',
      'display "R_R=" r(r)',
      'display "R_C=" r(c)',
      'display "R_CHI2=" %10.4f r(chi2)',
      'display "R_P=" %10.4f r(p)',
      'display "R_CHI2LR=" %10.4f r(chi2_lr)',
      'display "R_PLR=" %10.4f r(p_lr)',
      'display "R_CRAMV=" %10.4f r(CramersV)',
      'display "R_GAMMA=" %10.4f r(gamma)',
      'display "R_ASEGAM=" %10.4f r(ase_gam)',
      'display "R_TAUB=" %10.4f r(taub)',
      'display "R_ASETAUB=" %10.4f r(ase_taub)',
      'display "R_PEXACT=" %10.4f r(p_exact)'
    ),
    data = c("dose")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1/day\\s+20\\s+10\\s+2\\s+32")
  expect_manual_output_match(res, "2/day\\s+16\\s+12\\s+4\\s+32")
  expect_manual_output_match(res, "3/day\\s+10\\s+16\\s+6\\s+32")
  expect_manual_output_match(res, "Total\\s+46\\s+38\\s+12\\s+96")

  expect_manual_output_match(res, "Pearson chi2\\(4\\)\\s*=\\s*6\\.7780\\s+Pr\\s*=\\s*0\\.148")
  expect_manual_output_match(res, "Likelihood-ratio chi2\\(4\\)\\s*=\\s*6\\.9844\\s+Pr\\s*=\\s*0\\.137")
  expect_manual_output_match(res, "Cram[eé]r.?s V\\s*=\\s*0\\.1879")
  expect_manual_output_match(res, "gamma\\s*=\\s*0\\.3689\\s+ASE\\s*=\\s*0\\.129")
  expect_manual_output_match(res, "Kendall.?s tau-b\\s*=\\s*0\\.2378\\s+ASE\\s*=\\s*0\\.086")
  expect_manual_output_match(res, "Fisher.?s exact\\s*=\\s*0\\.145")

  expect_equal(manual_num(res, "R_N"), 96)
  expect_equal(manual_num(res, "R_R"), 3)
  expect_equal(manual_num(res, "R_C"), 3)
  expect_equal(manual_num(res, "R_CHI2"), 6.7780, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_P"), 0.1481, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_CHI2LR"), 6.9844, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_PLR"), 0.1367, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_CRAMV"), 0.1879, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_GAMMA"), 0.3689, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_ASEGAM"), 0.1287, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_TAUB"), 0.2378, tolerance = 1e-4)
  expect_equal(manual_num(res, "R_ASETAUB"), 0.0865, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_PEXACT"), 0.1449, tolerance = 1e-3)
})

test_that("tabulatetwoway: technical note N-way tables via by prefix", {
  res <- run_manual_example(
    c(
      'use "birthcat.dta", clear',
      "by agecat, sort: tabulate birthcat region"
    ),
    data = c("birthcat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "-> agecat = 19[-–]\\s*29")
  expect_manual_output_match(res, "29[-–]\\s*136\\s+11\\s+23\\s+11\\s+11\\s+56")
  expect_manual_output_match(res, "137[-–]\\s*195\\s+31\\s+97\\s+65\\s+46\\s+239")
  expect_manual_output_match(res, "196[-–]\\s*529\\s+4\\s+38\\s+59\\s+91\\s+192")
  expect_manual_output_match(res, "Total\\s+46\\s+158\\s+135\\s+148\\s+487")

  expect_manual_output_match(res, "-> agecat = 30[-–]\\s*34")
  expect_manual_output_match(res, "29[-–]\\s*136\\s+34\\s+27\\s+10\\s+8\\s+79")
  expect_manual_output_match(res, "137[-–]\\s*195\\s+48\\s+58\\s+45\\s+42\\s+193")
  expect_manual_output_match(res, "196[-–]\\s*529\\s+1\\s+3\\s+12\\s+21\\s+37")
  expect_manual_output_match(res, "Total\\s+83\\s+88\\s+67\\s+71\\s+309")

  expect_manual_output_match(res, "-> agecat = 35\\+")
  expect_manual_output_match(res, "29[-–]\\s*136\\s+34\\s+26\\s+27\\s+18\\s+105")
  expect_manual_output_match(res, "137[-–]\\s*195\\s+3\\s+4\\s+7\\s+4\\s+18")
  expect_manual_output_match(res, "196[-–]\\s*529\\s+0\\s+0\\s+4\\s+0\\s+4")
  expect_manual_output_match(res, "Total\\s+37\\s+30\\s+38\\s+22\\s+127")
})

test_that("tabulatetwoway: manual example 4 frequency-weighted tables", {
  res <- run_manual_example(
    c(
      'use "birthcat.dta", clear',
      "tabulate region agecat [fweight=pop]",
      'display "R_N=" %12.0f r(N)',
      'display "R_R=" r(r)',
      'display "R_C=" r(c)',
      "tabulate region agecat [fweight=pop], nofreq row"
    ),
    data = c("birthcat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "NE\\s+4721387\\s+10421387\\s+5323610\\s+20466384")
  expect_manual_output_match(res, "N Cntrl\\s+16901550\\s+8964756\\s+4015593\\s+29881899")
  expect_manual_output_match(res, "South\\s+13894254\\s+7686531\\s+4141863\\s+25722648")
  expect_manual_output_match(res, "West\\s+16698276\\s+7755255\\s+2375118\\s+26828649")
  expect_manual_output_match(res, "Total\\s+52215467\\s+34827929\\s+15856184\\s+102899580")

  expect_manual_output_match(res, "NE\\s+23\\.07\\s+50\\.92\\s+26\\.01\\s+100\\.00")
  expect_manual_output_match(res, "N Cntrl\\s+56\\.56\\s+30\\.00\\s+13\\.44\\s+100\\.00")
  expect_manual_output_match(res, "South\\s+54\\.02\\s+29\\.88\\s+16\\.10\\s+100\\.00")
  expect_manual_output_match(res, "West\\s+62\\.24\\s+28\\.91\\s+8\\.85\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+50\\.74\\s+33\\.85\\s+15\\.41\\s+100\\.00")

  expect_equal(manual_num(res, "R_N"), 102899580)
  expect_equal(manual_num(res, "R_R"), 4)
  expect_equal(manual_num(res, "R_C"), 3)
})

test_that("tabulatetwoway: manual example 5 immediate tables with tabi", {
  res <- run_manual_example(
    c(
      "tabi 30 18 \\ 38 14",
      'display "T1_N=" r(N)',
      'display "T1_R=" r(r)',
      'display "T1_C=" r(c)',
      'display "T1_PE=" %10.4f r(p_exact)',
      'display "T1_P1E=" %10.4f r(p1_exact)',
      "tabi 30 18 38 \\ 13 7 22, chi2 exact",
      'display "T2_CHI2=" %10.4f r(chi2)',
      'display "T2_P=" %10.4f r(p)',
      'display "T2_PE=" %10.4f r(p_exact)',
      "tabi 30 13 \\ 18 7 \\ 38 22, all exact col",
      'display "T3_CHI2=" %10.4f r(chi2)',
      'display "T3_LR=" %10.4f r(chi2_lr)',
      'display "T3_PLR=" %10.4f r(p_lr)',
      'display "T3_V=" %10.4f r(CramersV)',
      'display "T3_G=" %10.4f r(gamma)',
      'display "T3_ASEG=" %10.4f r(ase_gam)',
      'display "T3_TB=" %10.4f r(taub)',
      'display "T3_ASETB=" %10.4f r(ase_taub)',
      'display "T3_PE=" %10.4f r(p_exact)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # 2x2 default exact
  expect_manual_output_match(res, "1\\s+30\\s+18\\s+48")
  expect_manual_output_match(res, "2\\s+38\\s+14\\s+52")
  expect_manual_output_match(res, "Total\\s+68\\s+32\\s+100")
  expect_manual_output_match(res, "Fisher.?s exact\\s*=\\s*0\\.289")
  expect_manual_output_match(res, "1-sided Fisher.?s exact\\s*=\\s*0\\.179")

  expect_equal(manual_num(res, "T1_N"), 100)
  expect_equal(manual_num(res, "T1_R"), 2)
  expect_equal(manual_num(res, "T1_C"), 2)
  expect_equal(manual_num(res, "T1_PE"), 0.289, tolerance = 1e-3)
  expect_equal(manual_num(res, "T1_P1E"), 0.179, tolerance = 1e-3)

  # 2x3 chi2 exact
  expect_manual_output_match(res, "1\\s+30\\s+18\\s+38\\s+86")
  expect_manual_output_match(res, "2\\s+13\\s+7\\s+22\\s+42")
  expect_manual_output_match(res, "Total\\s+43\\s+25\\s+60\\s+128")
  expect_manual_output_match(res, "Pearson chi2\\(2\\)\\s*=\\s*0\\.7967\\s+Pr\\s*=\\s*0\\.671")
  expect_manual_output_match(res, "Fisher.?s exact\\s*=\\s*0\\.707")

  expect_equal(manual_num(res, "T2_CHI2"), 0.7967, tolerance = 1e-4)
  expect_equal(manual_num(res, "T2_P"), 0.671, tolerance = 1e-3)
  expect_equal(manual_num(res, "T2_PE"), 0.707, tolerance = 1e-3)

  # 3x2 all exact col
  expect_manual_output_match(res, "34\\.88\\s+30\\.95\\s+33\\.59")
  expect_manual_output_match(res, "20\\.93\\s+16\\.67\\s+19\\.53")
  expect_manual_output_match(res, "44\\.19\\s+52\\.38\\s+46\\.88")
  expect_manual_output_match(res, "Likelihood-ratio chi2\\(2\\)\\s*=\\s*0\\.7985\\s+Pr\\s*=\\s*0\\.671")
  expect_manual_output_match(res, "Cram[eé]r.?s V\\s*=\\s*0\\.0789")
  expect_manual_output_match(res, "gamma\\s*=\\s*0\\.1204\\s+ASE\\s*=\\s*0\\.160")
  expect_manual_output_match(res, "Kendall.?s tau-b\\s*=\\s*0\\.0630\\s+ASE\\s*=\\s*0\\.084")

  expect_equal(manual_num(res, "T3_CHI2"), 0.7967, tolerance = 1e-4)
  expect_equal(manual_num(res, "T3_LR"), 0.7985, tolerance = 1e-4)
  expect_equal(manual_num(res, "T3_PLR"), 0.671, tolerance = 1e-3)
  expect_equal(manual_num(res, "T3_V"), 0.0789, tolerance = 1e-4)
  expect_equal(manual_num(res, "T3_G"), 0.1204, tolerance = 1e-4)
  expect_equal(manual_num(res, "T3_ASEG"), 0.160, tolerance = 1e-3)
  expect_equal(manual_num(res, "T3_TB"), 0.0630, tolerance = 1e-4)
  expect_equal(manual_num(res, "T3_ASETB"), 0.084, tolerance = 1e-3)
  expect_equal(manual_num(res, "T3_PE"), 0.707, tolerance = 1e-3)
})

test_that("tabulatetwoway: technical note tabi, replace", {
  res <- run_manual_example(
    c(
      "tabi 30 18 \\ 38 14, replace",
      "list",
      "tabulate row col [fweight=pop], exact",
      'display "R_N=" r(N)',
      'display "R_PE=" %10.4f r(p_exact)',
      'display "R_P1E=" %10.4f r(p1_exact)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+30")
  expect_manual_output_match(res, "2\\.\\s+1\\s+2\\s+18")
  expect_manual_output_match(res, "3\\.\\s+2\\s+1\\s+38")
  expect_manual_output_match(res, "4\\.\\s+2\\s+2\\s+14")
  expect_manual_output_match(res, "Fisher.?s exact\\s*=\\s*0\\.289")
  expect_manual_output_match(res, "1-sided Fisher.?s exact\\s*=\\s*0\\.179")

  expect_equal(manual_num(res, "R_N"), 100)
  expect_equal(manual_num(res, "R_PE"), 0.289, tolerance = 1e-3)
  expect_equal(manual_num(res, "R_P1E"), 0.179, tolerance = 1e-3)
})

test_that("tabulatetwoway: N-way table via table command (page 12)", {
  res <- run_manual_example(
    c(
      'use "birthcat.dta", clear',
      "table (agecat birthcat) (region), nototals"
    ),
    data = c("birthcat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "19[-–]\\s*29")
  expect_manual_output_match(res, "29[-–]\\s*136\\s+11\\s+23\\s+11\\s+11")
  expect_manual_output_match(res, "137[-–]\\s*195\\s+31\\s+97\\s+65\\s+46")
  expect_manual_output_match(res, "196[-–]\\s*529\\s+4\\s+38\\s+59\\s+91")
  expect_manual_output_match(res, "30[-–]\\s*34")
  expect_manual_output_match(res, "29[-–]\\s*136\\s+34\\s+27\\s+10\\s+8")
  expect_manual_output_match(res, "137[-–]\\s*195\\s+48\\s+58\\s+45\\s+42")
  expect_manual_output_match(res, "196[-–]\\s*529\\s+1\\s+3\\s+12\\s+21")
  expect_manual_output_match(res, "35\\+")
  expect_manual_output_match(res, "29[-–]\\s*136\\s+34\\s+26\\s+27\\s+18")
  expect_manual_output_match(res, "137[-–]\\s*195\\s+3\\s+4\\s+7\\s+4")
  expect_manual_output_match(res, "196[-–]\\s*529\\s+4\\b")
})

test_that("tabulatetwoway: tab2 produces all pairwise two-way tables", {
  res <- run_manual_example(
    c(
      'use "birthcat.dta", clear',
      "tab2 agecat birthcat region, chi2"
    ),
    data = c("birthcat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "-> tabulation of agecat by birthcat")
  expect_manual_output_match(res, "-> tabulation of agecat by region")
  expect_manual_output_match(res, "-> tabulation of birthcat by region")
})

test_that("tabulatetwoway: tab2 equivalence to pairwise tabulate commands (page 16)", {
  res <- run_manual_example(
    c(
      'use "birthcat.dta", clear',
      "clonevar myvar = agecat",
      "clonevar thisvar = birthcat",
      "clonevar thatvar = region",
      "tab2 myvar thisvar thatvar, chi2",
      'display "TAB2_LAST_N=" r(N)',
      'display "TAB2_LAST_CHI2=" %12.6f r(chi2)',
      "tabulate myvar thisvar, chi2",
      'display "T12_N=" r(N)',
      'display "T12_CHI2=" %12.6f r(chi2)',
      "tabulate myvar thatvar, chi2",
      'display "T13_N=" r(N)',
      'display "T13_CHI2=" %12.6f r(chi2)',
      "tabulate thisvar thatvar, chi2",
      'display "T23_N=" r(N)',
      'display "T23_CHI2=" %12.6f r(chi2)'
    ),
    data = c("birthcat")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "-> tabulation of myvar by thisvar")
  expect_manual_output_match(res, "-> tabulation of myvar by thatvar")
  expect_manual_output_match(res, "-> tabulation of thisvar by thatvar")
  expect_equal(manual_num(res, "TAB2_LAST_N"), manual_num(res, "T23_N"))
  expect_equal(manual_num(res, "TAB2_LAST_CHI2"), manual_num(res, "T23_CHI2"), tolerance = 1e-6)
  expect_equal(manual_num(res, "T12_N"), 923)
  expect_equal(manual_num(res, "T13_N"), 956)
  expect_equal(manual_num(res, "T23_N"), 923)
})

test_that("tabulatetwoway: manual example 6 collect option and export", {
  res <- run_manual_example(
    c(
      'use "dose.dta", clear',
      "tabulate dose function, all exact collect",
      'display "R_COLL=" r(collection)',
      "collect dir",
      "collect label list dose",
      "collect label list function",
      "collect layout",
      "collect export tab2.html"
    ),
    data = c("dose")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_identical(manual_tag(res, "R_COLL"), "Tabulate")
  expect_manual_output_match(res, "Current:\\s+Tabulate")
  expect_manual_output_match(res, "Tabulate\\s+28")
  expect_manual_output_match(res, "Dimension:\\s+dose")
  expect_manual_output_match(res, "Dimension:\\s+function")
  expect_manual_output_match(res, "Collection:\\s+Tabulate")
  expect_manual_output_match(res, "Rows:\\s+dose#result\\s+result")
  expect_manual_output_match(res, "Columns:\\s+function\\s+_overall")
  expect_manual_output_match(res, "Table 1:\\s+5 x 4")
  expect_manual_output_match(res, "Table 2:\\s+6 x 1")
  expect_manual_output_match(res, "exported to file tab2\\.html")
  export_path <- file.path(res$workdir, "tab2.html")
  expect_true(file.exists(export_path) && file.info(export_path)$size > 0)
})
