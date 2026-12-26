# Stata 19 Base Reference Manual — tabulatesummarize
# https://www.stata.com/manuals/rtabulatesummarize.pdf
#
# Covers Remarks and examples (Examples 1–4 and Technical note):
#   - Example 1: tabulate foreign; tabulate foreign, summarize(mpg) + r()
#   - Technical note: oneway mpg foreign + r()
#   - Example 2: autocode() + tabulate wgtcat foreign, summarize(mpg) + r()
#   - Example 3: means, nofreq, means standard, nostandard options
#   - Example 4: collect option and collect dir / layout / preview / export

test_that("tabulatesummarize: Example 1 one-way tabulate and summarize(mpg) with r()", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "tabulate foreign",
      'display "T1_N=" r(N)',
      'display "T1_R=" r(r)',
      "tabulate foreign, summarize(mpg)",
      'display "T2_N=" r(N)',
      'display "T2_R=" r(r)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Domestic\\s+52\\s+70\\.27\\s+70\\.27")
  expect_manual_output_match(res, "Foreign\\s+22\\s+29\\.73\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+74\\s+100\\.00")
  expect_equal(manual_num(res, "T1_N"), 74)
  expect_equal(manual_num(res, "T1_R"), 2)

  expect_manual_output_match(res, "Summary\\s+of\\s+Mileage\\s+\\(mpg\\)")
  expect_manual_row_approx(res, "^\\s*Domestic\\s+19\\.", numeric(0), tol = 1e-6, label = "Domestic sum header")
  expect_manual_output_match(res, "Domestic\\s+19\\.826923\\s+4\\.7432972\\s+52")
  expect_manual_output_match(res, "Foreign\\s+24\\.772727\\s+6\\.6111869\\s+22")
  expect_manual_output_match(res, "Total\\s+21\\.297297\\s+5\\.7855032\\s+74")
  expect_equal(manual_num(res, "T2_N"), 74)
  expect_equal(manual_num(res, "T2_R"), 2)
})

test_that("tabulatesummarize: Technical note oneway mpg foreign and r() stored results", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "oneway mpg foreign",
      'display "OW_N=" r(N)',
      'display "OW_DFM=" r(df_m)',
      'display "OW_DFR=" r(df_r)',
      'display "OW_MSS=" r(mss)',
      'display "OW_RSS=" r(rss)',
      'display "OW_F=" r(F)',
      'display "OW_CHI2=" r(chi2bart)',
      'display "OW_DFBART=" r(df_bart)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Analysis\\s+of\\s+variance")
  expect_manual_row_approx(
    res, "^\\s*Between\\s+groups\\s+",
    c(378.153515, 1, 378.153515, 13.18, 0.0005),
    tol = 1e-2, label = "Between groups"
  )
  expect_manual_row_approx(
    res, "^\\s*Within\\s+groups\\s+",
    c(2065.30594, 72, 28.6848048),
    tol = 1e-4, label = "Within groups"
  )
  expect_manual_row_approx(
    res, "^\\s*Total\\s+",
    c(2443.45946, 73, 33.4720474),
    tol = 1e-4, label = "Total"
  )
  expect_manual_output_match(res, "Bartlett's\\s+equal-variances\\s+test:\\s+chi2\\(1\\)\\s*=\\s*3\\.4818\\s+Prob>chi2\\s*=\\s*0\\.062")

  expect_equal(manual_num(res, "OW_N"), 74)
  expect_equal(manual_num(res, "OW_DFM"), 1)
  expect_equal(manual_num(res, "OW_DFR"), 72)
  expect_equal(manual_num(res, "OW_MSS"), 378.153515, tolerance = 1e-5, scale = 1)
  expect_equal(manual_num(res, "OW_RSS"), 2065.30594, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "OW_F"), 13.18306, tolerance = 1e-4, scale = 1)
  expect_equal(manual_num(res, "OW_CHI2"), 3.4818, tolerance = 5e-5, scale = 1)
  expect_equal(manual_num(res, "OW_DFBART"), 1)
})

test_that("tabulatesummarize: Example 2 exact manual autocode() + two-way summarize(mpg)", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "generate wgtcat = autocode(weight,4,1760,4840)",
      "tabulate wgtcat foreign, summarize(mpg)",
      'display "T3_N=" r(N)',
      'display "T3_R=" r(r)',
      'display "T3_C=" r(c)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Means,\\s+Standard\\s+Deviations\\s+and\\s+Frequencies\\s+of\\s+Mileage\\s+\\(mpg\\)")
  expect_manual_row_approx(res, "^\\s*2530\\s+", c(28.285714, 27.0625, 27.434783), tol = 1e-5, label = "2530 means")
  expect_manual_row_approx(res, "^\\s*3300\\s+", c(21.75, 19.6, 21.238095), tol = 1e-5, label = "3300 means")
  expect_manual_row_approx(res, "^\\s*4070\\s+", c(17.26087, 14, 17.125), tol = 1e-5, label = "4070 means")
  expect_manual_output_match(res, "4840\\s*\\|\\s+14\\.6666[67]\\d*\\s+\\.\\s*\\|\\s+14\\.6666[67]\\d*")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(19.826923, 24.772727, 21.297297), tol = 1e-5, label = "Total means")
  expect_equal(manual_num(res, "T3_N"), 74)
  expect_equal(manual_num(res, "T3_R"), 4)
  expect_equal(manual_num(res, "T3_C"), 2)
})

test_that("tabulatesummarize: Example 2 two-way summarize(mpg) with manual bins and r()", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "gen wgtcat = 2530 if weight <= 2530",
      "replace wgtcat = 3300 if weight > 2530 & weight <= 3300",
      "replace wgtcat = 4070 if weight > 3300 & weight <= 4070",
      "replace wgtcat = 4840 if weight > 4070",
      "tabulate wgtcat foreign, summarize(mpg)",
      'display "T3_N=" r(N)',
      'display "T3_R=" r(r)',
      'display "T3_C=" r(c)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Means,\\s+Standard\\s+Deviations\\s+and\\s+Frequencies\\s+of\\s+Mileage\\s+\\(mpg\\)")
  expect_manual_output_match(res, "Domestic\\s+Foreign\\s*\\|\\s+Total")
  expect_manual_row_approx(res, "^\\s*2530\\s+", c(28.285714, 27.0625, 27.434783), tol = 1e-5, label = "2530 means")
  expect_manual_row_approx(res, "^\\s*3300\\s+", c(21.75, 19.6, 21.238095), tol = 1e-5, label = "3300 means")
  expect_manual_row_approx(res, "^\\s*4070\\s+", c(17.26087, 14, 17.125), tol = 1e-5, label = "4070 means")
  expect_manual_output_match(res, "4840\\s*\\|\\s+14\\.6666[67]\\d*\\s+\\.\\s*\\|\\s+14\\.6666[67]\\d*")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(19.826923, 24.772727, 21.297297), tol = 1e-5, label = "Total means")
  expect_equal(manual_num(res, "T3_N"), 74)
  expect_equal(manual_num(res, "T3_R"), 4)
  expect_equal(manual_num(res, "T3_C"), 2)
})

test_that("tabulatesummarize: Example 3 means and nofreq statistic-selection options", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "gen wgtcat = 2530 if weight <= 2530",
      "replace wgtcat = 3300 if weight > 2530 & weight <= 3300",
      "replace wgtcat = 4070 if weight > 3300 & weight <= 4070",
      "replace wgtcat = 4840 if weight > 4070",
      "tabulate wgtcat foreign, summarize(mpg) means",
      "tabulate wgtcat foreign, summarize(mpg) nofreq"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Means\\s+of\\s+Mileage\\s+\\(mpg\\)")
  expect_manual_output_match(res, "Means\\s+and\\s+Standard\\s+Deviations\\s+of\\s+Mileage\\s+\\(mpg\\)")
})

test_that("tabulatesummarize: Example 4 collect option and collect preview", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "gen wgtcat = 2530 if weight <= 2530",
      "replace wgtcat = 3300 if weight > 2530 & weight <= 3300",
      "replace wgtcat = 4070 if weight > 3300 & weight <= 4070",
      "replace wgtcat = 4840 if weight > 4070",
      "tabulate wgtcat foreign, summarize(mpg) collect",
      "collect dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Means,\\s+Standard\\s+Deviations\\s+and\\s+Frequencies\\s+of\\s+Mileage\\s+\\(mpg\\)")
  expect_manual_output_match(res, "Current:\\s+Tabulate")
  expect_manual_output_match(res, "Tabulate\\s+45")
})
