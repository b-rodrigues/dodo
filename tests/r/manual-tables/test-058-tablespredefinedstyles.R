# Stata 19 Customizable Tables and Collected Results Reference Manual — Predefined styles
# https://www.stata.com/manuals/tablespredefinedstyles.pdf
#
# Creating a new style example:
#   . collect clear
#   . collect style use style-table, replace
#   . collect style header, title(hide) level(label)
#   . collect style header result, level(hide)
#   . collect style showbase factor
#   . collect style save mytablereg, replace
# Then apply the saved style to another collection:
#   . collect style use mytablereg
# The predefined anova style installs a standard ANOVA layout (term rows,
# result[SS df MS F p] columns).

test_that("predefinedstyles: manual example creates and applies a custom style", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect create c1",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect style clear",
      "collect style use style-table, replace",
      "collect style header, title(hide) level(label)",
      "collect style header result, level(hide)",
      "collect style showbase factor",
      "collect style save mytablereg, replace",
      'display "COLL=" s(collection)',
      'display "FILE=" s(filename)',
      "collect preview",
      "collect create c2",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect style use mytablereg",
      'display "COLL2=" s(collection)',
      'display "FILE2=" s(filename)',
      "collect layout (colname) (result[_r_b _r_se])",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "mytablereg.stjson")))
  expect_equal(manual_tag(res, "COLL"), "c1")
  expect_true(grepl("mytablereg", manual_tag(res, "FILE")))
  expect_equal(manual_tag(res, "COLL2"), "c2")
  expect_true(grepl("mytablereg", manual_tag(res, "FILE2")))
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.0111315")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.0124786")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+1\\.041742")
  expect_manual_output_no_match(res, "Coefficient")
})

test_that("predefinedstyles: anova predefined style provides the ANOVA layout", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect style use anova, replace",
      "collect query layout",
      'display "ROWS=" s(rows)',
      'display "COLS=" s(columns)',
      'display "TABLES=" s(tables)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "ROWS"), "term")
  expect_equal(manual_tag(res, "COLS"), "result[SS df MS F p]")
  expect_equal(manual_tag(res, "TABLES"), "cmdset")
})

test_that("predefinedstyles: R oracle confirms the style example regression", {
  d <- manual_read_df("nhanes2")
  fit <- summary(lm(bpsystol ~ age + weight, data = d))
  expect_equal(unname(fit$coefficients["age", 1]), 0.6379892, tolerance = 1e-6)
  expect_equal(unname(fit$coefficients["age", 2]), 0.0111315, tolerance = 1e-6)
})
