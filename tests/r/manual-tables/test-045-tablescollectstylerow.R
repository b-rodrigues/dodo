# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style row
# https://www.stata.com/manuals/tablescollectstylerow.pdf
#
# Example 1: Working with factor variables
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly: collect _r_b: regress bpsystol i.agegrp i.sex
#   . collect layout (colname) (result)
#   . collect style header agegrp, title(label)
#   . collect style row split
#   . collect preview
#   . collect style row split, dups(first)
#   . collect preview
#   . collect style row stack
#   . collect preview
#   . collect style row stack, binder(":")
#   . collect preview
#   . collect style row stack, nobinder
#   . collect preview
#
# Example 2: Working with interactions
#   . collect create interaction
#   . quietly: collect _r_b: regress bpsystol race##sex
#   . collect layout (colname) (result)
#   . collect style row split, delimiter(" x ")
#   . collect preview
#   . collect style row split, nodelimiter
#   . collect preview
#   . collect style row split, nodelimiter titles(stack)
#   . collect preview
#   . collect style row split, nodelimiter titles(stack) nospan
#   . collect preview
#   . collect style row split, nodelimiter titles(stack) nospan spacer
#   . collect preview

test_that("collectstylerow: manual example 1 splits and stacks factor-variable row headers", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol i.agegrp i.sex",
      "collect layout (colname) (result)",
      "collect style header agegrp, title(label)",
      "collect style row split",
      "collect preview",
      "collect style row split, dups(first)",
      "collect preview",
      "collect style row stack",
      "collect preview",
      'collect style row stack, binder(":")',
      "collect preview",
      "collect style row stack, nobinder",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "20[-–]\\s*29\\s+0")
  expect_manual_output_match(res, "30[-–]\\s*39\\s+2\\.916153")
  expect_manual_output_match(res, "40[-–]\\s*49\\s+9\\.603552")
  expect_manual_output_match(res, "50[-–]\\s*59\\s+18\\.38803")
  expect_manual_output_match(res, "60[-–]\\s*69\\s+24\\.18566")
  expect_manual_output_match(res, "70\\+\\s+30\\.93702")
  expect_manual_output_match(res, "Sex\\s+Male\\s+0")
  expect_manual_output_match(res, "Female\\s+-4\\.015163")
  expect_manual_output_match(res, "Intercept\\s+119\\.4303")
  expect_manual_output_match(res, "Age group=20[-–]\\s*29\\s+0")
  expect_manual_output_match(res, "Age group:20[-–]\\s*29\\s+0")
  expect_manual_output_match(res, "^\\s*Age group\\s*$")
  expect_manual_output_match(res, "^\\s*20[-–]\\s*29\\s+0\\s*$")
})

test_that("collectstylerow: manual example 2 prints interaction headers", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "collect create interaction",
      "quietly: collect _r_b: regress bpsystol race##sex",
      "collect layout (colname) (result)",
      'collect style row split, delimiter(" x ")',
      "collect preview",
      "collect style row split, nodelimiter",
      "collect preview",
      "collect style row split, nodelimiter titles(stack)",
      "collect preview",
      "collect style row split, nodelimiter titles(stack) nospan",
      "collect preview",
      "collect style row split, nodelimiter titles(stack) nospan spacer",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "White x Male\\s+0")
  expect_manual_output_match(res, "Black x Female\\s+4\\.479353")
  expect_manual_output_match(res, "Other x Female\\s+\\.3729767")
  expect_manual_output_match(res, "Intercept\\s+132\\.8476")
  expect_manual_output_match(res, "Race\\s+Sex")
  expect_manual_output_match(res, "White\\s+Male\\s+0")
  expect_manual_output_match(res, "Black\\s+Female\\s+4\\.479353")
  expect_manual_output_match(res, "Other\\s+Female\\s+\\.3729767")
})

test_that("collectstylerow: R oracle confirms the regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit1 <- summary(lm(bpsystol ~ factor(agegrp) + factor(sex), data = d))
  expect_equal(unname(fit1$coefficients[c("factor(agegrp)2", "factor(agegrp)3",
                                          "factor(sex)2"), 1]),
               c(2.916153, 9.603552, -4.015163), tolerance = 5e-5)
  d$race <- factor(d$race, levels = 1:3, labels = c("White", "Black", "Other"))
  d$sex <- factor(d$sex, levels = 1:2, labels = c("Male", "Female"))
  fit2 <- summary(lm(bpsystol ~ race * sex, data = d))
  expect_equal(unname(fit2$coefficients[c("raceBlack:sexFemale", "raceOther:sexFemale"), 1]),
               c(4.479353, 0.3729767), tolerance = 1e-4)
})
