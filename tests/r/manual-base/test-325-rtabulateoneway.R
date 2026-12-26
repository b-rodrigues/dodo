# Stata 19 Base Reference Manual — tabulate oneway
# https://www.stata.com/manuals/rtabulateoneway.pdf
#
# Covers Examples 1-5 on hiway.dta, Technical note (generate()), tab1
# convenience command, stored results r(N)/r(r)/r(collection), and options
# nolabel, nofreq, sort, subpop(), matcell(), and matrow().

test_that("tabulateoneway: manual example 1 summarize and one-way table", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "summarize spdlimit",
      "tabulate spdlimit",
      'display "R_N=" r(N)',
      'display "R_R=" r(r)'
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "spdlimit\\s+39\\s+55\\s+5\\.848977\\s+40\\s+70")
  # Header displays variable label ("Speed limit"), not bare variable name.
  expect_manual_output_match(res, "Speed\\s+limit\\s+Freq\\.\\s+Percent\\s+Cum\\.")
  expect_manual_output_match(res, "40\\s+1\\s+2\\.56\\s+2\\.56")
  expect_manual_output_match(res, "45\\s+3\\s+7\\.69\\s+10\\.26")
  expect_manual_output_match(res, "50\\s+7\\s+17\\.95\\s+28\\.21")
  expect_manual_output_match(res, "55\\s+15\\s+38\\.46\\s+66\\.67")
  expect_manual_output_match(res, "60\\s+11\\s+28\\.21\\s+94\\.87")
  expect_manual_output_match(res, "65\\s+1\\s+2\\.56\\s+97\\.44")
  expect_manual_output_match(res, "70\\s+1\\s+2\\.56\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+39\\s+100\\.00")
  expect_equal(manual_num(res, "R_N"), 39)
  expect_equal(manual_num(res, "R_R"), 7)
})

test_that("tabulateoneway: manual example 2 plot option", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "tabulate spdlimit, plot"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Speed\\s+limit\\s+Freq\\.")
  expect_false(any(grepl("Percent", res$lines)), info = res$output)
  expect_manual_output_match(res, "40\\s+1\\s+\\*\\s*$")
  expect_manual_output_match(res, "45\\s+3\\s+\\*{3}\\s*$")
  expect_manual_output_match(res, "50\\s+7\\s+\\*{7}\\s*$")
  expect_manual_output_match(res, "55\\s+15\\s+\\*{15}\\s*$")
  expect_manual_output_match(res, "60\\s+11\\s+\\*{11}\\s*$")
  expect_manual_output_match(res, "65\\s+1\\s+\\*\\s*$")
  expect_manual_output_match(res, "70\\s+1\\s+\\*\\s*$")
  expect_manual_output_match(res, "Total\\s+39\\s*$")
})

test_that("tabulateoneway: manual example 3 recode, variable label, and value labels", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      "tabulate spdcat",
      'display "===LABELED==="',
      'label define scat 50 "40 to 50" 60 "55 to 60" 70 "Above 60"',
      "label values spdcat scat",
      'label variable spdcat "Speed Limit Category"',
      "tabulate spdcat",
      'display "R_N=" r(N)',
      'display "R_R=" r(r)'
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  sep <- grep("^===LABELED===$", res$lines)
  expect_true(length(sep) == 1L)
  unlabeled <- list(lines = res$lines[seq_len(sep[[1]] - 1L)], output = res$output)
  labeled <- list(lines = res$lines[seq(sep[[1]] + 1L, length(res$lines))], output = res$output)

  # Unlabeled table uses variable name and numeric codes.
  expect_manual_output_match(unlabeled, "spdcat\\s+Freq\\.\\s+Percent\\s+Cum\\.")
  expect_manual_output_match(unlabeled, "50\\s+11\\s+28\\.21\\s+28\\.21")
  expect_manual_output_match(unlabeled, "60\\s+26\\s+66\\.67\\s+94\\.87")
  expect_manual_output_match(unlabeled, "70\\s+2\\s+5\\.13\\s+100\\.00")
  expect_manual_output_match(unlabeled, "Total\\s+39\\s+100\\.00")

  # Labeled table uses variable label and value labels.
  expect_manual_output_match(labeled, "Speed\\s+Limit")
  expect_manual_output_match(labeled, "Category\\s+Freq\\.\\s+Percent\\s+Cum\\.")
  expect_manual_output_match(labeled, "40 to 50\\s+11\\s+28\\.21\\s+28\\.21")
  expect_manual_output_match(labeled, "55 to 60\\s+26\\s+66\\.67\\s+94\\.87")
  expect_manual_output_match(labeled, "Above 60\\s+2\\s+5\\.13\\s+100\\.00")
  expect_manual_output_match(labeled, "Total\\s+39\\s+100\\.00")
  expect_equal(manual_num(res, "R_N"), 39)
  expect_equal(manual_num(res, "R_R"), 3)
})

test_that("tabulateoneway: manual example 4 missing values and missing option", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      'label define scat 50 "40 to 50" 60 "55 to 60" 70 "Above 60"',
      "label values spdcat scat",
      'label variable spdcat "Speed Limit Category"',
      "replace spdcat=. in 39",
      "tabulate spdcat",
      'display "R_N_DROP=" r(N)',
      'display "R_R_DROP=" r(r)',
      'display "===MISSING==="',
      "tabulate spdcat, missing",
      'display "R_N_MISS=" r(N)',
      'display "R_R_MISS=" r(r)',
      "replace spdcat=70 in 39"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  sep <- grep("^===MISSING===$", res$lines)
  expect_true(length(sep) == 1L)
  drop_tab <- list(lines = res$lines[seq_len(sep[[1]] - 1L)], output = res$output)
  miss_tab <- list(lines = res$lines[seq(sep[[1]] + 1L, length(res$lines))], output = res$output)

  expect_manual_output_match(drop_tab, "40 to 50\\s+11\\s+28\\.95\\s+28\\.95")
  expect_manual_output_match(drop_tab, "55 to 60\\s+26\\s+68\\.42\\s+97\\.37")
  expect_manual_output_match(drop_tab, "Above 60\\s+1\\s+2\\.63\\s+100\\.00")
  expect_manual_output_match(drop_tab, "Total\\s+38\\s+100\\.00")
  expect_equal(manual_num(res, "R_N_DROP"), 38)
  expect_equal(manual_num(res, "R_R_DROP"), 3)

  expect_manual_output_match(miss_tab, "40 to 50\\s+11\\s+28\\.21\\s+28\\.21")
  expect_manual_output_match(miss_tab, "55 to 60\\s+26\\s+66\\.67\\s+94\\.87")
  expect_manual_output_match(miss_tab, "Above 60\\s+1\\s+2\\.56\\s+97\\.44")
  expect_manual_output_match(miss_tab, "\\.\\s+1\\s+2\\.56\\s+100\\.00")
  expect_manual_output_match(miss_tab, "Total\\s+39\\s+100\\.00")
  expect_equal(manual_num(res, "R_N_MISS"), 39)
  expect_equal(manual_num(res, "R_R_MISS"), 4)
})

test_that("tabulateoneway: technical note generate() indicator variables", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      'label define scat 50 "40 to 50" 60 "55 to 60" 70 "Above 60"',
      "label values spdcat scat",
      'label variable spdcat "Speed Limit Category"',
      "describe",
      "tabulate spdcat, generate(spd)",
      "describe",
      "summarize spdlimit if spd1==1",
      "summarize spdlimit if spd2==1",
      "summarize spdlimit if spd3==1"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variables:\\s+3")
  expect_manual_output_match(res, "Variables:\\s+6")
  expect_manual_output_match(res, "spd1\\s+byte\\s+%8\\.0g\\s+spdcat==40 to 50")
  expect_manual_output_match(res, "spd2\\s+byte\\s+%8\\.0g\\s+spdcat==55 to 60")
  expect_manual_output_match(res, "spd3\\s+byte\\s+%8\\.0g\\s+spdcat==Above 60")
  expect_manual_output_match(res, "spdlimit\\s+11\\s+47\\.72727\\s+3\\.437758\\s+40\\s+50")
  expect_manual_output_match(res, "spdlimit\\s+26\\s+57\\.11538\\s+2\\.519157\\s+55\\s+60")
  expect_manual_output_match(res, "spdlimit\\s+2\\s+67\\.5\\s+3\\.535534\\s+65\\s+70")
})

test_that("tabulateoneway: generate() propagates missing values to indicators", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      "replace spdcat=. in 39",
      "tabulate spdcat, generate(spd)",
      "list spdcat spd1 spd2 spd3 in 39"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "39\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
})

test_that("tabulateoneway: tab1 convenience command", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      "tab1 spdlimit spdcat, plot"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "55\\s+15\\s+\\*{15}")
  expect_manual_output_match(res, "60\\s+26\\s+\\*{26}")
})

test_that("tabulateoneway: manual example 5 collect option", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      'label define scat 50 "40 to 50" 60 "55 to 60" 70 "Above 60"',
      "label values spdcat scat",
      'label variable spdcat "Speed Limit Category"',
      "tabulate spdcat, collect",
      'display "R_COLL=" r(collection)',
      "collect dir",
      "collect label list result",
      "collect label list spdcat",
      "collect layout",
      "collect export tab1.pdf"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "R_COLL"), "Tabulate")
  expect_manual_output_match(res, "Current:\\s+Tabulate")
  expect_manual_output_match(res, "Tabulate\\s+11")
  expect_manual_output_match(res, "Rows:\\s+cmdset#spdcat")
  expect_manual_output_match(res, "Columns:\\s+result")
  expect_manual_output_match(res, "Table\\s+1:\\s+5\\s+x\\s+3")
})

test_that("tabulateoneway: nolabel option prints numeric codes instead of value labels", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      'label define scat 50 "40 to 50" 60 "55 to 60" 70 "Above 60"',
      "label values spdcat scat",
      "tabulate spdcat, nolabel"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*50\\s+11\\s+28\\.21\\s+28\\.21")
  expect_manual_output_match(res, "^\\s*60\\s+26\\s+66\\.67\\s+94\\.87")
  expect_manual_output_match(res, "^\\s*70\\s+2\\s+5\\.13\\s+100\\.00")
  expect_false(any(grepl("40 to 50", res$lines)), info = res$output)
})

test_that("tabulateoneway: nofreq option suppresses frequencies", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "tabulate spdlimit, nofreq"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_false(any(grepl("Freq\\.", res$lines)), info = res$output)
  expect_manual_output_match(res, "40\\s+2\\.56\\s+2\\.56")
  expect_manual_output_match(res, "Total\\s+100\\.00")
})

test_that("tabulateoneway: sort option orders rows by descending frequency then ascending value", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "tabulate spdlimit, sort"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "55\\s+15\\s+38\\.46\\s+38\\.46")
  expect_manual_output_match(res, "60\\s+11\\s+28\\.21\\s+66\\.67")
  expect_manual_output_match(res, "50\\s+7\\s+17\\.95\\s+84\\.62")
  expect_manual_output_match(res, "45\\s+3\\s+7\\.69\\s+92\\.31")
  expect_manual_output_match(res, "40\\s+1\\s+2\\.56\\s+94\\.87")
  expect_manual_output_match(res, "65\\s+1\\s+2\\.56\\s+97\\.44")
  expect_manual_output_match(res, "70\\s+1\\s+2\\.56\\s+100\\.00")
})

test_that("tabulateoneway: subpop() retains zero-frequency rows from outside subpopulation", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      "gen byte hi = spdlimit >= 55",
      "tabulate spdcat, subpop(hi)"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "50\\s+0\\s+0\\.00\\s+0\\.00")
  expect_manual_output_match(res, "60\\s+26\\s+92\\.86\\s+92\\.86")
  expect_manual_output_match(res, "70\\s+2\\s+7\\.14\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+28\\s+100\\.00")
})

test_that("tabulateoneway: matcell() and matrow() save frequencies and row values", {
  res <- run_manual_example(
    c(
      'use "hiway.dta"',
      "generate spdcat=recode(spdlimit,50,60,70)",
      "tabulate spdcat, matcell(freq) matrow(vals)",
      "matrix list freq",
      "matrix list vals"
    ),
    data = c("hiway")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "freq\\[3,1\\]")
  expect_manual_output_match(res, "r1\\s+11")
  expect_manual_output_match(res, "r2\\s+26")
  expect_manual_output_match(res, "r3\\s+2")
  expect_manual_output_match(res, "vals\\[3,1\\]")
  expect_manual_output_match(res, "r1\\s+50")
  expect_manual_output_match(res, "r2\\s+60")
  expect_manual_output_match(res, "r3\\s+70")
})
