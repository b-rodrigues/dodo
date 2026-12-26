# Stata 19 Base Reference Manual — pwmean
# https://www.stata.com/manuals/rpwmean.pdf
#
#   use "yield.dta"
#   pwmean yield, over(fertilizer) cimeans
#   pwmean yield, over(fertilizer) effects
#   pwmean yield, over(fertilizer) effects sort
#   pwmean yield, over(fertilizer) group sort
#   pwmean yield, over(fertilizer) effects sort mcompare(tukey)

test_that("pwmean: manual example output", {
  res <- run_manual_example(
    c(
      "use \"yield.dta\"",
      "pwmean yield, over(fertilizer) cimeans",
      "pwmean yield, over(fertilizer) effects",
      "pwmean yield, over(fertilizer) effects sort",
      "pwmean yield, over(fertilizer) group sort",
      "pwmean yield, over(fertilizer) effects sort mcompare(tukey)"
    )
    , data = c("yield")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "10-10-10\\s+41\\.36243\\s+1\\.124298\\s+39\\.14509\\s+43\\.57977")
  expect_manual_output_match(res, "18-24-06\\s+46\\.28523\\s+1\\.124298\\s+44\\.06789\\s+48\\.50258")
  expect_manual_output_match(res, "10-10-10\\s+3\\.62272\\s+1\\.589997\\s+2\\.28\\s+0\\.024\\s+\\.4869212\\s+6\\.758518")
  expect_manual_output_match(res, "18-24-06\\s+-6\\.161132\\s+1\\.589997\\s+-3\\.87\\s+0\\.000\\s+-9\\.29693\\s+-3\\.025333")
  expect_manual_output_match(res, "29-03-04\\s+40\\.1241\\s+1\\.124298\\s+A\\b")
  expect_manual_output_match(res, "16-04-08\\s+41\\.85306\\s+1\\.124298\\s+AB\\b")
  expect_manual_output_match(res, "10-08-22\\s+44\\.98515\\s+1\\.124298\\s+BC\\b")
  expect_manual_output_match(res, "18-24-06\\s+46\\.28523\\s+1\\.124298\\s+C\\b")
  expect_manual_output_match(res, "18-24-06\\s+-6\\.161132\\s+1\\.589997\\s+-3\\.87\\s+0\\.001\\s+-10\\.53914\\s+-1\\.78312")
  expect_manual_output_match(res, "10-10-10\\s+3\\.62272\\s+1\\.589997\\s+2\\.28\\s+0\\.156\\s+-\\.7552913\\s+8\\.000731")
})

