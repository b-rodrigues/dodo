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
  expect_manual_output_match(res, "price\\s+-1\\.014345\\s+\\.3742036\\s+-2\\.71\\s+0\\.007")
  expect_manual_output_match(res, "price\\s+\\.5773133\\s+\\.1749974\\s+3\\.30\\s+0\\.001")
  expect_manual_output_match(res, "\\(49 real changes made\\)")
  expect_manual_output_match(res, "option xb assumed; fitted values")
  # Expected summary stats at mean exogenous values from [R] reg3 Ex 2 coefficients
  expect_manual_output_match(res, "demand\\s+49\\s+12\\.618\\d*\\s+2\\.924\\d*\\s+6\\.76(79|8)\\d*\\s+19\\.03[67]\\d*")
  expect_manual_output_match(res, "supply\\s+49\\s+12\\.618\\d*\\s+1\\.664\\d*\\s+8\\.965\\d*\\s+15\\.94[78]\\d*")
  expect_manual_plot_saved(res, "fitted.svg")
})

