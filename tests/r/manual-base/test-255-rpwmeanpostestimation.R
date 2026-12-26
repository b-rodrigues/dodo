# Stata 19 Base Reference Manual — pwmeanpostestimation
# https://www.stata.com/manuals/rpwmeanpostestimation.pdf
#
#   use "yield.dta"
#   pwmean yield, over(fertilizer)
#   testnl (_b[4.fertilizer] - _b[5.fertilizer])/_b[5.fertilizer] = 0.1

test_that("pwmeanpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"yield.dta\"",
      "pwmean yield, over(fertilizer)",
      "testnl (_b[4.fertilizer] - _b[5.fertilizer])/_b[5.fertilizer] = 0.1"
    )
    , data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "10-08-22 vs 10-10-10\\s+3\\.62272\\s+1\\.589997\\s+\\.4869212\\s+6\\.758518")
  expect_manual_output_match(res, "29-03-04 vs 18-24-06\\s+-6\\.161132\\s+1\\.589997\\s+-9\\.29693\\s+-3\\.025333")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*1\\.57")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.2106")
})

