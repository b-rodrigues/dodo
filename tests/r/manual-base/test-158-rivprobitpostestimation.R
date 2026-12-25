# Stata 19 Base Reference Manual — ivprobit postestimation
# https://www.stata.com/manuals/rivprobitpostestimation.pdf
#
# Example 1 estimates the average structural function contrast from a 10%
# increase in the endogenous variable:
#   ivprobit fem_work fem_educ kids (other_inc = male_educ)
#   margins, at(other_inc = generate(other_inc))
#            at(other_inc = generate(other_inc*1.10))
#            contrast(at(r) nowald) predict(pr)

test_that("ivprobit postestimation: manual example 1 ASF contrast for 10% income increase", {
  res <- run_manual_example(
    c(
      'use "laborsup.dta", clear',
      "ivprobit fem_work fem_educ kids (other_inc = male_educ)",
      "margins, at(other_inc = generate(other_inc)) at(other_inc = generate(other_inc*1.10)) contrast(at(r) nowald) predict(pr)"
    ),
    data = "laborsup"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Contrasts of predictive margins\\s+Number of obs = 500")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Average structural function probabilities, predict\\(pr\\)")
  expect_manual_output_match(res, "1\\._at: other_inc =\\s+other_inc")
  expect_manual_output_match(res, "2\\._at: other_inc = other_inc\\*1\\.10")
  expect_manual_output_match(res, "\\(2 vs 1\\)\\s+-\\s*\\.0762151\\s+\\.0100472\\s+-\\s*\\.0959073\\s+-\\s*\\.0565229")
})

test_that("ivprobit postestimation: R oracle confirms positive income scale", {
  d <- as.data.frame(haven::read_dta(manual_data_path("laborsup")))
  expect_equal(nrow(d), 500)
  expect_true(all(d$other_inc[d$other_inc > 0] > 0))
  expect_equal(mean(d$other_inc * 1.10), mean(d$other_inc) * 1.10, tolerance = 1e-12)
  expect_false(any(d$fem_educ == d$kids))
})
