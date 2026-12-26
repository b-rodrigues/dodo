# Stata 19 Base Reference Manual — nbregpostestimation
# https://www.stata.com/manuals/rnbregpostestimation.pdf
#
#   use "rod93.dta"
#   nbreg deaths i.cohort, nolog
#   predict count
#   predict p, pr(0, deaths)
#   summarize deaths count p

test_that("nbregpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "rod93.dta", clear',
      "nbreg deaths i.cohort, nolog",
      "predict count",
      "predict p, pr(0, deaths)",
      "summarize deaths count p"
    ),
    data = c("rod93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(option n assumed; predicted number of events\\)")
  expect_manual_output_match(res, "deaths\\s+21\\s+84\\.66667\\s+48\\.84192\\s+10\\s+197")
  expect_manual_output_match(res, "count\\s+21\\s+84\\.66667\\s+4\\.00773\\s+80\\s+89\\.57143")
  expect_manual_output_match(res, "p\\s+21\\s+\\.4991542\\s+\\.2743702\\s+\\.0070255\\s+\\.9801285")
})
