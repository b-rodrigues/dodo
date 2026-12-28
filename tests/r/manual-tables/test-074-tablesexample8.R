# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 8
# https://www.stata.com/manuals/tablesexample8.pdf
#
# Example 8: Tables for ANOVA.
# Uses nhanes2l with anova collected, predefined anova style, and cmdset selection.

test_that("tablesexample8: ANOVA table with predefined anova style", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect create ex8",
      "quietly: collect : anova bpsystol sex race",
      "collect style use anova, replace",
      "collect preview",
      "quietly: collect: anova bpsystol sex##race",
      "collect layout (cmdset) (result[cmdline])",
      "collect style use anova, layout",
      "collect style autolevels cmdset 2, clear",
      "collect preview"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Collection: ex8")
  expect_manual_output_match(res, "Rows: term")
  expect_manual_output_match(res, "Columns: result\\[SS df MS F p\\]")
  expect_manual_output_match(res, "Tables: cmdset")
  expect_manual_output_match(res, "SS\\s+df\\s+MS\\s+F statistic\\s+Prob>F")
  expect_manual_output_match(res, "Model\\s+48978\\.71\\s+3\\s+16326\\.24\\s+30\\.24\\s+<0\\.0001")
  expect_manual_output_match(res, "sex\\s+38166\\.29\\s+1\\s+38166\\.29\\s+70\\.70\\s+<0\\.0001")
  expect_manual_output_match(res, "race\\s+11316\\.64\\s+2\\s+5658\\.32\\s+10\\.48\\s+<0\\.0001")
  expect_manual_output_match(res, "Residual\\s+5585691\\.32\\s+10,347\\s+539\\.84")
  expect_manual_output_match(res, "Total\\s+5634670\\.03\\s+10,350\\s+544\\.41")

  expect_manual_output_match(res, "Rows: cmdset")
  expect_manual_output_match(res, "Columns: result\\[cmdline\\]")
  expect_manual_output_match(res, "Table 1: 2 x 1")
  expect_manual_output_match(res, "Model\\s+[0-9]")
  expect_manual_output_match(res, "Residual")
  expect_manual_output_match(res, "Total")
})

test_that("tablesexample8: R oracle reproduces the ANOVA sums of squares and F statistics", {
  d <- manual_read_df("nhanes2l")
  fit <- stats::lm(bpsystol ~ factor(sex) + factor(race), data = d)
  a <- stats::anova(fit)
  model_ss <- sum(a$`Sum Sq`[1:2])
  resid_ss <- a$`Sum Sq`[3]
  total_ss <- model_ss + resid_ss
  df_resid <- a$Df[3]

  expect_equal(round(model_ss, 2), 48978.71, tolerance = 0)
  expect_equal(round(resid_ss, 2), 5585691.32, tolerance = 0)
  expect_equal(round(total_ss, 2), 5634670.03, tolerance = 0)

  ss_drop <- stats::drop1(fit)$`Sum of Sq`
  sex_ss <- ss_drop[2]
  race_ss <- ss_drop[3]
  expect_equal(round(sex_ss, 2), 38166.29, tolerance = 0)
  expect_equal(round(race_ss, 2), 11316.64, tolerance = 0)

  ms_resid <- resid_ss / df_resid
  expect_equal(round(model_ss / 3 / ms_resid, 2), 30.24, tolerance = 0)
  expect_equal(round(sex_ss / ms_resid, 2), 70.70, tolerance = 0)
  expect_equal(round(race_ss / 2 / ms_resid, 2), 10.48, tolerance = 0)
})
