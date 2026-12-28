# Stata 19 Bayesian Model Averaging Reference Manual — bmastats msize
# https://www.stata.com/manuals/bmabmastatsmsize.pdf
#
# Example 1: Model-size analysis after BMA regression using enumeration
#   use performance, clear
#   bmaregress rating complaints-advance
#   bmastats msize

test_that("BMA manual 011 bmastats msize: prior and posterior model sizes match manual", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance",
      "bmastats msize",
      "return list",
      "bmastats msize, constant",
      "return list"
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model-size summary")
  expect_manual_output_match(res, "Number of models = 64")
  expect_manual_output_match(res, "Minimum = 0")
  expect_manual_output_match(res, "Maximum = 6")
  expect_manual_output_match(res, "Mean\\s+Median")
  expect_manual_output_match(res, "Prior")
  expect_manual_output_match(res, "Posterior")
  expect_manual_output_match(res, "Analytical\\s+3\\.0000\\s+3")
  expect_manual_output_match(res, "Analytical\\s+1\\.6986\\s+1")
  expect_manual_output_match(res, "Note: Frequency summaries not available\\.")

  expect_manual_output_match(res, "r\\(k models\\)\\s*=\\s*64")
  expect_manual_output_match(res, "r\\(msize mean prior\\)\\s*=\\s*3")
  expect_manual_output_match(res, "r\\(msize mean a\\)\\s*=\\s*1\\.6986")
  expect_manual_output_match(res, "r\\(constant\\)\\s*=\\s*0")
  expect_manual_output_match(res, "r\\(constant\\)\\s*=\\s*1")

  # With constant, model size includes the intercept: range 1 to 7 and means +1.
  expect_manual_output_match(res, "Minimum = 1")
  expect_manual_output_match(res, "Maximum = 7")
  expect_manual_output_match(res, "Analytical\\s+4\\.0000\\s+4")
  expect_manual_output_match(res, "Analytical\\s+2\\.6986\\s+2")
})
