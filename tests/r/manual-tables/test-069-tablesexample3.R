# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 3
# https://www.stata.com/manuals/tablesexample3.pdf
#
# Example 3: Table of comparative summary statistics.
# Uses nhanes2l with table, collect levelsof/style/recode, and final preview.

run_ex3_table1 <- function() {
  run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (var) (sex), statistic(fvfrequency diabetes) statistic(fvpercent diabetes) statistic(mean age bmi) statistic(sd age bmi) statistic(fvfrequency hlthstat) statistic(fvpercent hlthstat) statistic(mean bpsystol) statistic(sd bpsystol) nformat(%6.2f mean sd)",
      "collect levelsof result",
      "collect style header result, level(hide)",
      "collect preview",
      "collect style row stack, nobinder spacer",
      "collect style cell border_block, border(right, pattern(nil))",
      "collect preview",
      "collect recode result fvfrequency=mean fvpercent=sd",
      "collect layout (var) (sex[1 2]#result)",
      'collect style cell result[sd]#var[i.diabetes i.hlthstat], sformat("%s%%")',
      'collect style cell result[sd]#var[age bmi bpsystol], sformat("(%s)")',
      "collect style cell result[mean]#var[i.diabetes i.hlthstat], nformat(%4.0f)",
      "collect preview"
    ),
    data = "nhanes2l"
  )
}

test_that("tablesexample3: comparative summary statistics table and customization", {
  res <- run_ex3_table1()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Male\\s+Female\\s+Total")
  expect_manual_output_match(res, "Diabetes status=Not diabetic")
  expect_manual_output_match(res, "Factor-variable frequency\\s+4,698\\s+5,152\\s+9,850")
  expect_manual_output_match(res, "Factor-variable percent\\s+95\\.58\\s+94\\.81\\s+95\\.18")
  expect_manual_output_match(res, "Mean\\s+47\\.42\\s+47\\.72\\s+47\\.58")
  expect_manual_output_match(res, "Standard deviation\\s+17\\.17\\s+17\\.26\\s+17\\.21")
  expect_manual_output_match(res, "Health status=Excellent")
  expect_manual_output_match(res, "Factor-variable frequency\\s+1,252\\s+1,155\\s+2,407")
  expect_manual_output_match(res, "Factor-variable percent\\s+25\\.50\\s+21\\.29\\s+23\\.29")
  expect_manual_output_match(res, "Collection: Table")
  expect_manual_output_match(res, "Dimension: result")
  expect_manual_output_match(res, "Levels: fvfrequency fvpercent mean sd")
  expect_manual_output_match(res, "Rows: var")
  expect_manual_output_match(res, "Columns: sex\\[1 2\\]#result")

  expect_manual_output_match(res, "Sex")
  expect_manual_output_match(res, "Male\\s+Female")
  expect_manual_output_match(res, "Not diabetic\\s+4698\\s+95\\.58%\\s+5152\\s+94\\.81%")
  expect_manual_output_match(res, "Diabetic\\s+217\\s+4\\.42%\\s+282\\s+5\\.19%")
  expect_manual_output_match(res, "Age \\(years\\)\\s+47\\.42\\s+\\(17\\.17\\)\\s+47\\.72\\s+\\(17\\.26\\)")
  expect_manual_output_match(res, "Body mass index \\(BMI\\)\\s+25\\.51\\s+\\(4\\.02\\)\\s+25\\.56\\s+\\(5\\.60\\)")
  expect_manual_output_match(res, "Excellent\\s+1252\\s+25\\.50%\\s+1155\\s+21\\.29%")
  expect_manual_output_match(res, "Very good\\s+1213\\s+24\\.71%\\s+1378\\s+25\\.40%")
  expect_manual_output_match(res, "Good\\s+1340\\s+27\\.30%\\s+1598\\s+29\\.45%")
  expect_manual_output_match(res, "Fair\\s+722\\s+14\\.71%\\s+948\\s+17\\.47%")
  expect_manual_output_match(res, "Poor\\s+382\\s+7\\.78%\\s+347\\s+6\\.40%")
  expect_manual_output_match(res, "Systolic blood pressure\\s+132\\.89\\s+\\(20\\.99\\)\\s+129\\.07\\s+\\(25\\.13\\)")
})

test_that("tablesexample3: known gap - initial unhidden table row collapsing and exact Table 1 row count", {
  skip("Known Dodo gap: initial unhidden table row collapsing and exact Table 1 row count")
  res <- run_ex3_table1()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "Systolic blood pressure\\s+132\\.89\\s+129\\.07\\s+130\\.88")
  expect_manual_output_match(res, "Table 1: 15 x 4")
})

test_that("tablesexample3: R oracle reproduces frequencies, percentages, means, and SDs", {
  d <- manual_read_df("nhanes2l")

  sex <- d$sex
  diabetes <- d$diabetes
  hlthstat <- d$hlthstat

  expect_equal(
    as.numeric(table(sex, diabetes)),
    c(4698, 5152, 217, 282),
    tolerance = 0
  )
  pct_diabetes <- prop.table(table(sex, diabetes), 1) * 100
  expect_equal(
    as.numeric(round(pct_diabetes, 2)),
    c(95.58, 94.81, 4.42, 5.19),
    tolerance = 0
  )

  expect_equal(
    as.numeric(table(sex, hlthstat)),
    c(1252, 1155, 1213, 1378, 1340, 1598, 722, 948, 382, 347),
    tolerance = 0
  )
  pct_hlth <- prop.table(table(sex, hlthstat), 1) * 100
  expect_equal(
    as.numeric(round(pct_hlth, 2)),
    c(25.50, 21.29, 24.71, 25.40, 27.30, 29.45, 14.71, 17.47, 7.78, 6.40),
    tolerance = 0
  )

  stats_by_sex <- function(v) {
    c(
      mean_m = mean(v[sex == 1], na.rm = TRUE),
      sd_m = stats::sd(v[sex == 1], na.rm = TRUE),
      mean_f = mean(v[sex == 2], na.rm = TRUE),
      sd_f = stats::sd(v[sex == 2], na.rm = TRUE),
      mean_t = mean(v, na.rm = TRUE),
      sd_t = stats::sd(v, na.rm = TRUE)
    )
  }
  age_stats <- stats_by_sex(d$age)
  expect_equal(
    unname(round(age_stats, 2)),
    c(47.42, 17.17, 47.72, 17.26, 47.58, 17.21),
    tolerance = 0
  )
  bmi_stats <- stats_by_sex(d$bmi)
  expect_equal(
    unname(round(bmi_stats, 2)),
    c(25.51, 4.02, 25.56, 5.60, 25.54, 4.91),
    tolerance = 0
  )
  bp_stats <- stats_by_sex(d$bpsystol)
  expect_equal(
    unname(round(bp_stats, 2)),
    c(132.89, 20.99, 129.07, 25.13, 130.88, 23.33),
    tolerance = 0
  )
})
