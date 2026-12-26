# Stata 19 Base Reference Manual — predict
# https://www.stata.com/manuals/rpredict.pdf
#
#   use "auto.dta"
#   regress mpg weight if foreign
#   predict pmpg if e(sample)
#   summarize if e(sample)

test_that("predict: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg weight if foreign",
      "predict pmpg if e(sample)",
      "summarize if e(sample)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "weight\\s+-\\.010426\\s+\\.0024942\\s+-4\\.18\\s+0\\.000\\s+-\\.0156287\\s+-\\.0052232")
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_output_match(res, "\\(52 missing values generated\\)")
  expect_manual_output_match(res, "mpg\\s+22\\s+24\\.77273\\s+6\\.611187\\s+14\\s+41")
  expect_manual_output_match(res, "weight\\s+22\\s+2315\\.909\\s+433\\.0035\\s+1760\\s+3420")
  expect_manual_output_match(res, "pmpg\\s+22\\s+24\\.77273\\s+4\\.514476\\s+13\\.26152\\s+30\\.56861")
})

