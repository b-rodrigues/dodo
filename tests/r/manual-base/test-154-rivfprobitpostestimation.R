# Stata 19 Base Reference Manual — ivfprobit postestimation
# https://www.stata.com/manuals/rivfprobitpostestimation.pdf
#
# Example 1 computes average marginal effects from the conditional mean:
#   ivfprobit prate c.ltotemp##c.ltotemp i.sole (mrate = c.age##c.age)
#   margins, dydx(mrate) predict(cm)

test_that("ivfprobit postestimation: manual example 1 average marginal effect of mrate", {
  res <- run_manual_example(
    c(
      'use "401k.dta", clear',
      "ivfprobit prate c.ltotemp##c.ltotemp i.sole (mrate = c.age##c.age)",
      "margins, dydx(mrate) predict(cm)"
    ),
    data = "401k"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 4,075")
  expect_manual_output_match(res, "Model VCE: Robust")
  expect_manual_output_match(res, "Expression: Conditional mean of prate, predict\\(cm\\)")
  expect_manual_output_match(res, "dy/dx wrt: mrate")
  expect_manual_output_match(res, "mrate\\s+\\.5288314\\s+\\.0442438\\s+11\\.95\\s+0\\.000\\s+\\.4421152\\s+\\.6155477")
})

test_that("ivfprobit postestimation: R oracle validates estimation sample and mrate support", {
  d <- as.data.frame(haven::read_dta(manual_data_path("401k")))
  expect_equal(nrow(d), 4075)
  expect_true(all(d$mrate >= 0))
  expect_true(all(d$age >= 0))
  expect_true(all(d$ltotemp > 0))
  expect_true(all(d$sole %in% c(0, 1)))
})
