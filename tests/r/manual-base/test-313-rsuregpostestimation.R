# Stata 19 Base Reference Manual — suregpostestimation
# https://www.stata.com/manuals/rsuregpostestimation.pdf
#
#   use "auto.dta"
#   sureg (price foreign length) (weight foreign length), small dfk
#   predict phat, equation(price)
#   predict what, equation(weight)
#   summarize price phat weight what
#   predict diff, equation(price, weight) difference
#   generate mydiff = phat - what
#   summarize diff mydiff

test_that("suregpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "sureg (price foreign length) (weight foreign length), small dfk",
      "predict phat, equation(price)",
      "predict what, equation(weight)",
      "summarize price phat weight what",
      "predict diff, equation(price, weight) difference",
      "generate mydiff = phat - what",
      "summarize diff mydiff"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "price\\s+74\\s+6165\\.257\\s+2949\\.496\\s+3291\\s+15906")
  expect_manual_output_match(res, "phat\\s+74\\s+6165\\.257\\s+1656\\.407\\s+1639\\.872\\s+9398\\.138")
  expect_manual_output_match(res, "weight\\s+74\\s+3019\\.459\\s+777\\.1936\\s+1760\\s+4840")
  expect_manual_output_match(res, "what\\s+74\\s+3019\\.459\\s+736\\.9666\\s+1481\\.199\\s+4476\\.331")
  expect_manual_output_match(res, "^\\s*diff\\s+74\\s+3145\\.797\\s+1233\\.26\\s+-132\\.2275\\s+5505\\.914")
  expect_manual_output_match(res, "^\\s*mydiff\\s+74\\s+3145\\.797\\s+1233\\.26\\s+-132\\.2275\\s+5505\\.914")
})

