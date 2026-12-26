# Stata 19 Base Reference Manual — oprobitpostestimation
# https://www.stata.com/manuals/roprobitpostestimation.pdf
#
#   use "fullauto.dta"
#   oprobit rep77 foreign length mpg
#   predict poor fair avg good exc
#   list make model exc good if rep77>=., sep(4) divider

test_that("oprobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fullauto.dta\"",
      "oprobit rep77 foreign length mpg",
      "predict poor fair avg good exc",
      "list make model exc good if rep77>=., sep(4) divider"
    )
    , data = c("fullauto")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option pr assumed; predicted probabilities")
  expect_manual_output_match(res, "3\\.\\s+AMC\\s+Spirit\\s+\\.0006044\\s+\\.0351813")
  expect_manual_output_match(res, "44\\.\\s+Merc\\.\\s+Monarch\\s+\\.0093209\\s+\\.1700846")
  expect_manual_output_match(res, "53\\.\\s+Peugeot\\s+604\\s+\\.0734199\\s+\\.4202766")
  expect_manual_output_match(res, "63\\.\\s+Pont\\.\\s+Phoenix\\s+\\.0234156\\s+\\.266771")
})

