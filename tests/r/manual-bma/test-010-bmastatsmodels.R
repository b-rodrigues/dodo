# Stata 19 Bayesian Model Averaging Reference Manual — bmastats models
# https://www.stata.com/manuals/bmabmastatsmodels.pdf
#
# Example 1: Tour of the bmastats models command
#   use performance, clear
#   bmaregress rating complaints-advance
#   bmastats models
#   bmastats models, cumulative(0.9)

test_that("BMA manual 010 bmastats models: default and cumulative model summaries match manual", {
  res <- run_manual_example(
    c(
      'use "performance.dta", clear',
      "bmaregress rating complaints-advance",
      "bmastats models",
      'display "M1_PMPTYPE=" r(pmptype)',
      "return list",
      "bmastats models, cumulative(0.9)",
      'display "M2_PMPTYPE=" r(pmptype)',
      "return list"
    ),
    data = "performance"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Computing model probabilities \\.\\.\\.")
  expect_manual_output_match(res, "Model summary\\s+Number of models:")
  expect_manual_output_match(res, "Visited =\\s+64")
  expect_manual_output_match(res, "Reported =\\s+5")
  expect_manual_output_match(res, "Analytical PMP\\s+Model size")
  expect_manual_output_match(res, "1\\s+\\.5556\\s+1")
  expect_manual_output_match(res, "2\\s+\\.1169\\s+2")
  expect_manual_output_match(res, "3\\s+\\.04072\\s+2")
  expect_manual_output_match(res, "4\\s+\\.03932\\s+2")
  expect_manual_output_match(res, "5\\s+\\.03804\\s+2")

  expect_manual_output_match(res, "Variable-inclusion summary")
  expect_manual_output_match(res, "complaints\\s+x\\s+x\\s+x\\s+x\\s+x")
  expect_manual_output_match(res, "learning\\s+x")
  expect_manual_output_match(res, "raises\\s+x")
  expect_manual_output_match(res, "privileges\\s+x")
  expect_manual_output_match(res, "advance\\s+x")
  expect_manual_output_match(res, "Legend:")
  expect_manual_output_match(res, "x - estimated")

  expect_equal(manual_tag(res, "M1_PMPTYPE"), "analytical")
  expect_manual_output_match(res, "r\\(k models\\)\\s*=\\s*64")
  expect_manual_output_match(res, "r\\(k models rpt\\)\\s*=\\s*5")
  expect_manual_output_match(res, "r\\(summary\\)\\s*:\\s*5\\s*x\\s*\\d+")
  expect_manual_output_match(res, "r\\(rank\\)\\s*:\\s*\\d+\\s*x\\s*\\d+")
  expect_manual_output_match(res, "r\\(varinclmat\\)\\s*:\\s*\\d+\\s*x\\s*\\d+")

  expect_manual_output_match(res, "Reported =\\s+10")
  expect_manual_output_match(res, "Analytical CPMP\\s+Model size")
  expect_manual_output_match(res, "1\\s+\\.5556\\s+1")
  expect_manual_output_match(res, "2\\s+\\.6724\\s+2")
  expect_manual_output_match(res, "3\\s+\\.7132\\s+2")
  expect_manual_output_match(res, "4\\s+\\.7525\\s+2")
  expect_manual_output_match(res, "5\\s+\\.7905\\s+2")
  expect_manual_output_match(res, "6\\s+\\.8271\\s+2")
  expect_manual_output_match(res, "7\\s+\\.8598\\s+3")
  expect_manual_output_match(res, "8\\s+\\.8796\\s+3")
  expect_manual_output_match(res, "9\\s+\\.8942\\s+3")
  expect_manual_output_match(res, "10\\s+\\.9086\\s+3")
  expect_equal(manual_tag(res, "M2_PMPTYPE"), "analytical")
  expect_manual_output_match(res, "r\\(k models rpt\\)\\s*=\\s*10")
})
