# Stata 19 Base Reference Manual — hetprobit postestimation
# https://www.stata.com/manuals/rhetprobitpostestimation.pdf
#
# Example 1 uses the simulated heteroskedastic probit model from example 2 of
# [R] hetprobit to compare predicted probabilities and standard deviations with
# the true simulated values:
#   hetprobit y x, het(xhet) vce(robust) nolog
#   predict phat
#   generate diff_p = phat - p
#   summarize diff_p
#   predict sigmahat, sigma
#   generate diff_s = sigmahat - sigma
#   summarize diff_s

test_that("hetprobit postestimation: manual example 1 predicted probabilities and sigmas", {
  res <- run_manual_example(
    c(
      "set obs 1000",
      "set seed 1234567",
      "generate x = 1-2*runiform()",
      "generate xhet = runiform()",
      "generate sigma = exp(1.5*xhet)",
      "generate p = normal((0.3+2*x)/sigma)",
      "generate y = cond(runiform()<=p,1,0)",
      "hetprobit y x, het(xhet) vce(robust) nolog",
      "predict phat",
      "generate diff_p = phat - p",
      "summarize diff_p",
      "predict sigmahat, sigma",
      "generate diff_s = sigmahat - sigma",
      "summarize diff_s"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(option pr assumed; Pr\\(y\\)\\)")
  expect_manual_output_match(res, "diff_p\\s+1,000\\s+\\.0082805\\s+\\.0103027\\s+-\\s*\\.0169849\\s+\\.0396469")
  expect_manual_output_match(res, "diff_s\\s+1,000\\s+-\\s*\\.2579493\\s+\\.2126614\\s+-\\s*\\.7661171\\s+-\\s*\\.000025")
})
