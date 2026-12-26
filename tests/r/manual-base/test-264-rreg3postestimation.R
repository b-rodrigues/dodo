# Stata 19 Base Reference Manual — reg3postestimation
# https://www.stata.com/manuals/rreg3postestimation.pdf
#
#   use "supDem.dta"
#   global demand "(qDemand: quantity price pcompete income)"
#   global supply "(qSupply: quantity price praw)"
#   reg3 $demand $supply, endog(price)
#   summarize pcompete, meanonly
#   replace pcompete = r(mean)
#   summarize income, meanonly
#   replace income = r(mean)
#   summarize praw, meanonly
#   replace praw = r(mean)
#   predict demand, equation(qDemand)
#   predict supply, equation(qSupply)
#   graph twoway line demand price, sort || line supply price, ytitle(" ") legend(label(1 "Fitted values: qDemand") label(2 "Fitted values: qSupply"))

test_that("reg3postestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "supDem.dta", clear',
      "global demand \"(qDemand: quantity price pcompete income)\"",
      "global supply \"(qSupply: quantity price praw)\"",
      "reg3 $demand $supply, endog(price)",
      "summarize pcompete, meanonly",
      "replace pcompete = r(mean)",
      "summarize income, meanonly",
      "replace income = r(mean)",
      "summarize praw, meanonly",
      "replace praw = r(mean)",
      "predict demand, equation(qDemand)",
      "predict supply, equation(qSupply)",
      "graph twoway line demand price, sort || line supply price, ytitle(\" \") legend(label(1 \"Fitted values: qDemand\") label(2 \"Fitted values: qSupply\")) saving(fitted.gph, replace)",
      "summarize demand supply",
      "graph export fitted.svg, replace"
    )
    , data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(49 real changes made\\)")
  expect_manual_output_match(res, "option xb assumed; fitted values")
  expect_manual_output_match(res, "demand\\s+49")
  expect_manual_output_match(res, "supply\\s+49")
  expect_manual_plot_saved(res, "fitted.svg")
})

