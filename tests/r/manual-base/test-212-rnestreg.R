# Stata 19 Base Reference Manual — nestreg
# https://www.stata.com/manuals/rnestreg.pdf
#
#   use "census4.dta"
#   nestreg: regress brate (medage) (c.medage#c.medage) (i.region)
#   use "lbw.dta"
#   nestreg, lr: logistic low (i.race smoke ui) (age lwt ptl ht)

test_that("nestreg: manual example output", {
  res <- run_manual_example(
    c(
      'use "census4.dta", clear',
      "nestreg: regress brate (medage) (c.medage#c.medage) (i.region)",
      'use "lbw.dta", clear',
      "nestreg, lr: logistic low (i.race smoke ui) (age lwt ptl ht)"
    ),
    data = c("census4", "lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Linear nestreg block summary table
  expect_manual_output_match(res, "1\\s+164\\.72\\s+1\\s+48\\s+0\\.0000\\s+0\\.7743")
  expect_manual_output_match(res, "2\\s+35\\.25\\s+1\\s+47\\s+0\\.0000\\s+0\\.8711\\s+0\\.0967")
  expect_manual_output_match(res, "3\\s+8\\.85\\s+3\\s+44\\s+0\\.0001\\s+0\\.9196\\s+0\\.0485")
  # Likelihood-ratio nestreg block summary table
  expect_manual_output_match(res, "1\\s+-107\\.934\\s+18\\.80\\s+4\\s+0\\.0009\\s+225\\.8681\\s+242\\.0768")
  expect_manual_output_match(res, "2\\s+-100\\.724\\s+14\\.42\\s+4\\s+0\\.0061\\s+219\\.448\\s+248\\.6237")
})
