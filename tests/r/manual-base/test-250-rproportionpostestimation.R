# Stata 19 Base Reference Manual — proportionpostestimation
# https://www.stata.com/manuals/rproportionpostestimation.pdf
#
#   use "auto.dta"
#   proportion rep78, over(foreign)
#   test 4.rep78@0.foreign=4.rep78@1.foreign

test_that("proportionpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "proportion rep78, over(foreign)",
      "test 4.rep78@0.foreign=4.rep78@1.foreign",
      "generate highprice = price>5000",
      "proportion highprice, over(foreign)",
      "nlcom OR: (_b[1.highprice@1.foreign]/_b[0.highprice@1.foreign])/(_b[1.highprice@0.foreign]/_b[0.highprice@0.foreign])"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "F\\(\\s+1,\\s+68\\)\\s+=\\s+3\\.92")
  expect_manual_output_match(res, "Prob > F =\\s+0\\.0518")
  expect_manual_output_match(res, "0 Domestic\\s+\\.5576923\\s+\\.0688744\\s+\\.4195373\\s+\\.6874611")
  expect_manual_output_match(res, "1 Foreign\\s+\\.6363636\\s+\\.1025593\\s+\\.4197778\\s+\\.808906")
  expect_manual_output_match(res, "OR\\s+2\\.206522\\s+1\\.155825\\s+1\\.91\\s+0\\.056\\s+-\\.0588533\\s+4\\.471897")
})

