# Stata 19 Customizable Tables and Collected Results Reference Manual — Predefined styles
# https://www.stata.com/manuals/tablespredefinedstyles.pdf
#
# Creating a new style:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . table, command(regress bpsystol age weight) ///
#            command(regress bpsystol age weight i.region)
#   . collect style header, title(hide) level(label)
#   . collect style header command, level(value)
#   . collect style showbase factor
#   . collect preview
#   . collect style clear
#   . collect style use style-table, replace
#   . collect style header, title(hide) level(label)
#   . collect style header command, level(value)
#   . collect style showbase factor
#   . collect style save mytablereg, replace
#   . table, command(regress bpsystol age weight) ///
#            command(regress bpsystol age weight i.region) style(mytablereg)
#
# The anova predefined style and layout variant:
#   . collect style use anova, replace
#   . collect style use anova, layout override

test_that("predefinedstyles: manual example creates and applies a custom style", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "table, command(regress bpsystol age weight) command(regress bpsystol age weight i.region)",
      "collect style header, title(hide) level(label)",
      "collect style header command, level(value)",
      "collect style showbase factor",
      "collect preview",
      "collect style clear",
      "collect style use style-table, replace",
      "collect style header, title(hide) level(label)",
      "collect style header command, level(value)",
      "collect style showbase factor",
      "collect style save mytablereg, replace",
      'display "FILE=" s(filename)',
      'display "COLL=" s(collection)',
      "table, command(regress bpsystol age weight) command(regress bpsystol age weight i.region) style(mytablereg)"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(file.exists(file.path(res$workdir, "mytablereg.stjson")))
  expect_true(grepl("mytablereg", manual_tag(res, "FILE")))
  # The table command stores its results in the collection named Table.
  expect_equal(manual_tag(res, "COLL"), "Table")
  expect_manual_output_match(res, "regress bpsystol age weight")
  expect_manual_output_match(res, "\\.6379892")
  expect_manual_output_match(res, "\\.4069041")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6379892\\s+\\.0111315")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4069041\\s+\\.0124786")
  expect_manual_output_match(res, "Intercept\\s+71\\.27096\\s+1\\.041742")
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
      'display "TABLES=" s(tables)',
      "collect style use anova, layout override"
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
