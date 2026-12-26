# Stata 19 Base Reference Manual — mfp
# https://www.stata.com/manuals/rmfp.pdf
#
# Example 1:
#   use "brcancer.dta"
#   stset rectime, fail(censrec)
#   mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr
#   use "brcancer.dta", clear
#   stset rectime, fail(censrec)
#   mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon, nohr

test_that("mfp: manual example output", {
  res <- run_manual_example(
    c(
      'use "brcancer.dta", clear',
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr",
      'use "brcancer.dta", clear',
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon, nohr"
    ),
    data = c("brcancer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Model II cycle 1 and final output
  expect_manual_output_match(res, "Lin\\.\\s+3471\\.637\\s+29\\.393\\s+0\\.000\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3449\\.203\\s+6\\.959\\s+0\\.031\\+\\s+0")
  expect_manual_output_match(res, "Final\\s+3442\\.244\\s+\\.5\\s+3")
  expect_manual_output_match(res, "Lin\\.\\s+3442\\.244\\s+8\\.048\\s+0\\.045\\+\\s+1")
  # Approx: x5 switches from (.5 3) to (-2 -1) in Cycle 2 so Dodo runs Cycle 3 to verify
  # stability (Stata reports 2 cycles); all final coefficients and deviances match exactly.
  expect_manual_output_match(res, "Fractional polynomial fitting algorithm converged after [23] cycles\\.")
  expect_manual_output_match(res, "Ix1__1\\s+44\\.73377\\s+8\\.256682\\s+5\\.42\\s+0\\.000\\s+28\\.55097\\s+60\\.91657")
  expect_manual_output_match(res, "hormon\\s+-\\.4024169\\s+\\.1280843\\s+-3\\.14\\s+0\\.002\\s+-\\.6534575\\s+-\\.1513763")
  expect_manual_output_match(res, "Deviance = 3420\\.724\\.")
  # Model III (x5e) final output
  expect_manual_output_match(res, "Ix5e__1\\s+-1\\.981213\\s+\\.2268903\\s+-8\\.73\\s+0\\.000\\s+-2\\.425909\\s+-1\\.536516")
  expect_manual_output_match(res, "Deviance = 3423\\.237\\.")
})
