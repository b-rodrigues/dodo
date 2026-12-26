# Stata 19 Base Reference Manual — mfppostestimation
# https://www.stata.com/manuals/rmfppostestimation.pdf
#
#   use "brcancer.dta"
#   stset rectime, fail(censrec)
#   mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr
#   fracplot x1
#   fracpred sepx1, stdp for(x1)
#   summarize sepx1

test_that("mfppostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"brcancer.dta\"",
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr",
      "fracplot x1",
      "fracpred sepx1, stdp for(x1)",
      "summarize sepx1"
    )
    , data = c("brcancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "sepx1\\s+686\\s+\\.0542654\\s+\\.0471993\\s+\\.0003304\\s+\\.6862065")
})

