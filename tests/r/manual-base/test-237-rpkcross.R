# Stata 19 Base Reference Manual — pkcross
# https://www.stata.com/manuals/rpkcross.pdf
#
#   use "chowliu.dta"
#   pkshape id seq period1 period2, order(RT TR)
#   pkcross outcome
#   pkcross outcome, param(1)

test_that("pkcross: manual example output", {
  res <- run_manual_example(
    c(
      "use \"chowliu.dta\"",
      "pkshape id seq period1 period2, order(RT TR)",
      "pkcross outcome",
      "pkcross outcome, param(1)"
    )
    , data = c("chowliu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Residuals\\s+16211\\.49\\s+22\\s+736\\.89\\s+4\\.41\\s+0\\.0005")
  expect_manual_output_match(res, "Residuals\\s+3679\\.43\\s+22\\s+167\\.25")
  expect_manual_output_match(res, "Residuals\\s+19890\\.92\\s+44\\s+452\\.07")
})

