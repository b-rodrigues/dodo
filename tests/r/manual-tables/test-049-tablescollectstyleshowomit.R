# Stata 19 Customizable Tables and Collected Results Reference Manual — collect style showomit
# https://www.stata.com/manuals/tablescollectstyleshowomit.pdf
#
# Remarks:
#   collect style showomit controls whether coefficients and related
#   statistics are shown for omitted covariates. By default, omitted
#   coefficients are displayed.
#   . collect style showomit off
# Stored results: s(collection). collect query showomit stores s(showomit).

test_that("collectstyleshowomit: omitted coefficient is shown by default", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "generate age2 = age",
      "quietly: collect _r_b: regress bpsystol age age2",
      "collect layout (colname) (result[_r_b])"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6520775")
  expect_manual_output_match(res, "age2")
  expect_manual_output_match(res, "Intercept\\s+99\\.85603")
})

test_that("collectstyleshowomit: off suppresses omitted covariates in the table", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "generate age2 = age",
      "quietly: collect _r_b: regress bpsystol age age2",
      "collect style showomit off",
      'display "COLL=" s(collection)',
      "collect query showomit",
      'display "SHOWOMIT=" s(showomit)',
      "collect layout (colname) (result[_r_b])"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(tolower(manual_tag(res, "SHOWOMIT")), "off")
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6520775")
  expect_manual_output_no_match(res, "\\bage2\\b")
  expect_manual_output_match(res, "Intercept\\s+99\\.85603")
})

test_that("collectstyleshowomit: R oracle confirms the non-omitted coefficient", {
  d <- manual_read_df("nhanes2")
  d$age2 <- d$age
  fit <- lm(bpsystol ~ age + age2, data = d)
  expect_equal(unname(stats::coef(fit)["age"]), 0.6520775, tolerance = 1e-6)
  expect_equal(unname(stats::coef(fit)["(Intercept)"]), 99.85603, tolerance = 1e-5)
  expect_true(is.na(stats::coef(fit)["age2"]))
})
