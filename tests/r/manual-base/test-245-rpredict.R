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
  expect_manual_output_match(res, "Model\\s+427\\.990298\\s+1\\s+427\\.990298\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0005")
  expect_manual_output_match(res, "Residual\\s+489\\.873338\\s+20\\s+24\\.4936669\\s+R-squared\\s+=\\s+0\\.4663")
  expect_manual_output_match(res, "weight\\s+-\\.010426\\s+\\.0024942\\s+-4\\.18\\s+0\\.000\\s+-\\.0156287\\s+-\\.0052232")
  expect_manual_output_match(res, "_cons\\s+48\\.9183\\s+5\\.871851\\s+8\\.33\\s+0\\.000\\s+36\\.66983\\s+61\\.16676")
})

