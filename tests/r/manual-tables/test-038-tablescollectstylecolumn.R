# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style column
# https://www.stata.com/manuals/tablescollectstylecolumn.pdf
#
# Example 1: Working with factor variables
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol i.agegrp
#   . collect layout (result) (colname)
#   . collect style column, dups(center)
#   . collect preview
# The centered duplicate header prints:
#   Age group                                               Intercept
#   20- 29  30- 39  40- 49  50- 59  60- 69  70+
#   Coefficient  0  2.89081  9.597631  18.32889  24.17618  30.82992  117.3466
#
# Example 2: Working with interactions
#   . collect create interaction
#   . quietly: collect _r_b: regress bpsystol sex##race
#   . collect style cell, nformat(%6.2f)
#   . collect style showbase off
#   . collect layout (result) (colname)
#   . collect style column, delimiter(" x ")
#   . collect style cell result, halign(center)
#   . collect preview
# Prints Female x Black, Female x Other, and the coefficient row.

test_that("collectstylecolumn: manual example 1 shows duplicate headers once", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      "collect layout (result) (colname)",
      "collect style column, dups(center)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(sum(grepl("Age group", res$lines)) == 1,
              info = paste(res$lines, collapse = "\n"))
  expect_manual_output_match(res, "Age group\\s+Intercept")
  expect_manual_output_match(res, "20[-–]\\s*29\\s+30[-–]\\s*39\\s+40[-–]\\s*49\\s+50[-–]\\s*59\\s+60[-–]\\s*69\\s+70\\+")
  expect_manual_output_match(res, "Coefficient\\s+0\\s+2\\.89081\\s+9\\.597631\\s+18\\.32889\\s+24\\.17618\\s+30\\.82992\\s+117\\.3466")
})

test_that("collectstylecolumn: manual example 2 prints interaction headers", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect create interaction",
      "quietly: collect _r_b: regress bpsystol sex##race",
      "collect style cell, nformat(%6.2f)",
      "collect style showbase off",
      "collect layout (result) (colname)",
      'collect style column, delimiter(" x ")',
      "collect style cell result, halign(center)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Female x Black")
  expect_manual_output_match(res, "Female x Other")
  expect_manual_output_match(res, "Coefficient\\s+-4\\.32\\s+0\\.84\\s+-2\\.18\\s+4\\.48\\s+0\\.37\\s+132\\.85")
})

test_that("collectstylecolumn: manual example 3 uses binder for factor levels", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp",
      "collect layout (result) (colname)",
      "collect style column, dups(center)",
      "collect preview",
      "collect create interaction",
      "quietly: collect _r_b: regress bpsystol sex##race",
      "collect style cell, nformat(%6.2f)",
      "collect style showbase off",
      "collect layout (result) (colname)",
      'collect style column, delimiter(" x ")',
      "collect style cell result, halign(center)",
      "collect preview",
      "collect set default",
      'collect style column, binder(":")',
      "collect style header agegrp, title(label)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Age group:20[-–]\\s*29")
  expect_manual_output_match(res, "Age group:30[-–]\\s*39")
  expect_manual_output_match(res, "Coefficient\\s+0\\s+2\\.89081")
})

test_that("collectstylecolumn: R oracle confirms the regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit <- summary(lm(bpsystol ~ factor(agegrp), data = d))
  expect_equal(unname(fit$coefficients[c("(Intercept)", "factor(agegrp)2", "factor(agegrp)3",
                                         "factor(agegrp)4", "factor(agegrp)5",
                                         "factor(agegrp)6"), 1]),
               c(117.3466, 2.89081, 9.597631, 18.32889, 24.17618, 30.82992),
               tolerance = 5e-5)
  d$sex <- factor(d$sex)
  d$race <- factor(d$race)
  fit2 <- summary(lm(bpsystol ~ sex * race, data = d))
  expect_equal(unname(fit2$coefficients[c("(Intercept)", "sex2", "race2", "race3"), 1]),
               c(132.8476, -4.32123, 0.8423655, -2.177732), tolerance = 1e-4)
})
