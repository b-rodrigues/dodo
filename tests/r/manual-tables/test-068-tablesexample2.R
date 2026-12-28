# Stata 19 Customizable Tables and Collected Results Reference Manual — Example 2
# https://www.stata.com/manuals/tablesexample2.pdf
#
# Example 2: Table of medians and rank-sum test results.
# Uses nhanes2l with table, ranksum via foreach, and collect styling.

run_ex2_ranksum <- function() {
  run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "table (var) (diabetes), statistic(median age weight bpsystol tcresult iron) nototals",
      "ranksum age, by(diabetes)",
      "foreach x in age weight bpsystol tcresult iron {",
      "    quietly: collect r(p), tag(var[`x']): ranksum `x', by(diabetes)",
      "}",
      "collect layout (var) (diabetes result)",
      "collect label list result",
      'collect label levels result p "p-value", modify',
      "collect preview",
      "collect style header diabetes, title(hide)",
      "collect style cell result[p], nformat(%5.3f)",
      "collect style cell border_block, border(right, pattern(nil))",
      "collect preview",
      "collect style cell result[p], minimum(0.001)",
      "collect preview"
    ),
    data = "nhanes2l"
  )
}

test_that("tablesexample2: medians and rank-sum p-values are laid out and displayed", {
  res <- run_ex2_ranksum()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Diabetes status")
  expect_manual_output_match(res, "Not diabetic\\s+Diabetic")
  expect_manual_output_match(res, "Age \\(years\\)\\s+48\\s+64")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+70\\.19\\s+74\\.84")
  expect_manual_output_match(res, "Systolic blood pressure\\s+128\\s+142")
  expect_manual_output_match(res, "Serum cholesterol \\(mg/dL\\)\\s+212\\s+223")
  expect_manual_output_match(res, "Serum iron \\(mcg/dL\\)\\s+96\\s+88")

  expect_manual_output_match(res, "Dimension: result")
  expect_manual_output_match(res, "Level labels:")
  expect_manual_output_match(res, "p\\s+Two-sided p-value from normal approximation")
  expect_manual_output_match(res, "median\\s+Median")

  expect_manual_output_match(res, "Age \\(years\\)\\s+48\\s+64\\s+9\\.33e-69")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+70\\.19\\s+74\\.84\\s+1\\.12e-10")
  expect_manual_output_match(res, "Systolic blood pressure\\s+128\\s+142\\s+3\\.61e-43")
  expect_manual_output_match(res, "Serum cholesterol \\(mg/dL\\)\\s+212\\s+223\\s+\\.0000178")
  expect_manual_output_match(res, "Serum iron \\(mcg/dL\\)\\s+96\\s+88\\s+2\\.17e-08")

  expect_manual_output_match(res, "Not diabetic\\s+Diabetic\\s+p-value")
  expect_manual_output_match(res, "Age \\(years\\)\\s+48\\s+64\\s+0\\.000")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+70\\.19\\s+74\\.84\\s+0\\.000")
  expect_manual_output_match(res, "Systolic blood pressure\\s+128\\s+142\\s+0\\.000")
  expect_manual_output_match(res, "Serum cholesterol \\(mg/dL\\)\\s+212\\s+223\\s+0\\.000")
  expect_manual_output_match(res, "Serum iron \\(mcg/dL\\)\\s+96\\s+88\\s+0\\.000")

  expect_manual_output_match(res, "Age \\(years\\)\\s+48\\s+64\\s+<0\\.001")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+70\\.19\\s+74\\.84\\s+<0\\.001")
  expect_manual_output_match(res, "Systolic blood pressure\\s+128\\s+142\\s+<0\\.001")
  expect_manual_output_match(res, "Serum cholesterol \\(mg/dL\\)\\s+212\\s+223\\s+<0\\.001")
  expect_manual_output_match(res, "Serum iron \\(mcg/dL\\)\\s+96\\s+88\\s+<0\\.001")
})

test_that("tablesexample2: known gap - top-row alignment of single-level result header beside titled dim", {
  skip("Known Dodo gap: top-row alignment of single-level result header beside titled dim")
  res <- run_ex2_ranksum()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "Diabetes status\\s+p-value")
})

test_that("tablesexample2: R oracle reproduces medians and rank-sum p-values", {
  d <- manual_read_df("nhanes2l")
  vars <- c("age", "weight", "bpsystol", "tcresult", "iron")

  medians <- t(vapply(vars, function(v) {
    c(
      as.numeric(stats::median(d[[v]][d$diabetes == 0], na.rm = TRUE)),
      as.numeric(stats::median(d[[v]][d$diabetes == 1], na.rm = TRUE))
    )
  }, numeric(2)))
  rownames(medians) <- vars
  expected_medians <- matrix(
    c(48, 64, 70.19, 74.84, 128, 142, 212, 223, 96, 88),
    ncol = 2, byrow = TRUE,
    dimnames = list(vars, NULL)
  )
  expect_equal(round(unname(medians), 2), unname(expected_medians), tolerance = 0)

  pvals <- vapply(vars, function(v) {
    x0 <- d[[v]][d$diabetes == 0]
    x1 <- d[[v]][d$diabetes == 1]
    stats::wilcox.test(x0, x1, exact = FALSE)$p.value
  }, numeric(1))
  expected_p <- c(9.33e-69, 1.12e-10, 3.61e-43, 1.78e-5, 2.17e-8)
  expect_true(all(abs(pvals - expected_p) / expected_p < 0.01))
})
