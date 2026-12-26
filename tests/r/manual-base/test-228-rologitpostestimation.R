# Stata 19 Base Reference Manual — ologitpostestimation
# https://www.stata.com/manuals/rologitpostestimation.pdf
#
#   use "fullauto.dta"
#   ologit rep77 foreign length mpg
#   predict poor fair avg good exc
#   list exc good make model rep78 if rep77>=., sep(4) divider

test_that("ologitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "ologit rep77 foreign length mpg",
      "predict poor fair avg good exc",
      "list exc good make model rep78 if rep77>=., sep(4) divider"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option pr assumed; predicted probabilities")
  expect_manual_output_match(res, "3\\.\\s+\\.0033341\\s+\\.0393056\\s+AMC\\s+Spirit")
  expect_manual_output_match(res, "44\\.\\s+\\.015697\\s+\\.1594413\\s+Merc\\.\\s+Monarch")
  expect_manual_output_match(res, "53\\.\\s+\\.065272\\s+\\.4165188\\s+Peugeot\\s+604")
  expect_manual_output_match(res, "63\\.\\s+\\.0294961\\s+\\.2585825\\s+Pont\\.\\s+Phoenix")
})

