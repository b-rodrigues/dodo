# Stata 19 Multilevel Mixed-Effects Reference Manual — estat group
# https://www.stata.com/manuals/meestatgroup.pdf
#
# Cross-referenced example:
# - Example 3 in [ME] mixed postestimation (productivity.dta)

test_that("ME manual 003 estat group: productivity.dta 3-level nested summary matches manual", {
  res <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'mixed gsp private emp hwy water other unemp || region: || state:',
      'display "GRP_BEGIN"',
      'estat group'
    ),
    data = "productivity"
  )

  expect_identical(res$status, 0L, info = res$output)

  grp <- manual_section(res, "GRP_BEGIN")
  expect_manual_output_match(grp, "Group variable\\s+groups\\s+Minimum\\s+Average\\s+Maximum")
  expect_manual_row_approx(grp, "^\\s*region\\s+", c(9, 51, 90.7, 136), tol = 0.1, label = "region")
  expect_manual_row_approx(grp, "^\\s*state\\s+", c(48, 17, 17.0, 17), tol = 0.1, label = "state")
})
