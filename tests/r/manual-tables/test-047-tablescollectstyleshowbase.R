# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style showbase
# https://www.stata.com/manuals/tablescollectstyleshowbase.pdf
#
# Remarks example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b _r_se: regress bpsystol sex##agegrp
#   . collect layout (colname) (result)
# Displays all base levels, 21 x 2.
#   . collect style showbase factor
#   . collect preview
# Shows main-effect base levels but hides interaction base levels.
#   . collect style showbase off
#   . collect preview
# Hides all base levels.

test_that("collectstyleshowbase: manual example default shows all base levels", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol sex##agegrp",
      "collect layout (colname) (result)",
      "collect style showbase factor",
      "collect preview",
      "collect style showbase off",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Table 1: 21 x 2")
  expect_manual_output_match(res, "Male\\s+0\\s+0")
  expect_manual_output_match(res, "Female\\s+-12\\.60132\\s+\\.8402299")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+0\\s+0")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+\\.7956175\\s+\\.9473117")
  expect_manual_output_match(res, "Male # 20[-–]\\s*29\\s+0\\s+0")
  expect_manual_output_match(res, "Female # 20[-–]\\s*29\\s+0\\s+0")
  expect_manual_output_match(res, "Female # 30[-–]\\s*39\\s+4\\.140156\\s+1\\.31031")
  expect_manual_output_match(res, "Female # 70\\+\\s+15\\.86608\\s+1\\.542296")
  expect_manual_output_match(res, "Intercept\\s+123\\.8862\\s+\\.6052954")
})

test_that("collectstyleshowbase: factor keeps main-effect bases and hides interaction bases", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol sex##agegrp",
      "collect style showbase factor",
      'display "COLL=" s(collection)',
      "collect layout (colname) (result)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_manual_output_match(res, "Male\\s+0\\s+0")
  expect_manual_output_match(res, "Female\\s+-12\\.60132\\s+\\.8402299")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+0\\s+0")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+\\.7956175\\s+\\.9473117")
  expect_manual_output_no_match(res, "Male #")
  expect_manual_output_no_match(res, "Female # 20[-–]\\s*29")
  expect_manual_output_match(res, "Female # 30[-–]\\s*39\\s+4\\.140156\\s+1\\.31031")
  expect_manual_output_match(res, "Intercept\\s+123\\.8862\\s+\\.6052954")
})

test_that("collectstyleshowbase: off hides all base levels", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol sex##agegrp",
      "collect style showbase off",
      "collect layout (colname) (result)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Female\\s+-12\\.60132\\s+\\.8402299")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+\\.7956175\\s+\\.9473117")
  expect_manual_output_match(res, "Female # 30[-–]\\s*39\\s+4\\.140156\\s+1\\.31031")
  expect_manual_output_match(res, "Female # 70\\+\\s+15\\.86608\\s+1\\.542296")
  expect_manual_output_match(res, "Intercept\\s+123\\.8862\\s+\\.6052954")
  expect_manual_output_no_match(res, "\\bMale\\b")
  expect_manual_output_no_match(res, "20[-–]\\s*29")
})

test_that("collectstyleshowbase: R oracle confirms the base-level regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit <- summary(lm(bpsystol ~ factor(sex) * factor(agegrp), data = d))
  expect_equal(unname(fit$coefficients["factor(sex)2", 1]), -12.60132, tolerance = 5e-4)
  expect_equal(unname(fit$coefficients["factor(agegrp)2", 1]), 0.7956175, tolerance = 5e-5)
  expect_equal(unname(fit$coefficients["factor(agegrp)6", 1]), 22.50889, tolerance = 5e-5)
  expect_equal(unname(fit$coefficients["(Intercept)", 1]), 123.8862, tolerance = 5e-4)
})
