# Stata 19 Choice Models Reference Manual — cmxtmixlogit postestimation
# https://www.stata.com/manuals/cmcmxtmixlogitpostestimation.pdf
#
# Note: The PDF entry contains no worked `. ` examples; these tests verify the
# documented predict (pr, xb, scores), estat (ic, summarize, vce), and margins
# contracts on the transport dataset from [CM] cmxtmixlogit Example 1.

test_that("CM manual 017 cmxtmixlogit postestimation: predict pr/xb/scores, estat, margins", {
  res <- run_manual_example(
    c(
      'use "transport.dta", clear',
      "cmset id t alt",
      "quietly cmxtmixlogit choice trcost, random(trtime) casevars(age income)",
      "predict p_pr, pr",
      "predict p_xb, xb",
      "predict sc*, scores",
      "bysort _caseid: egen p_sum = total(p_pr)",
      "summarize p_sum",
      'display "PSUM_MIN=" %12.8f r(min)',
      'display "PSUM_MAX=" %12.8f r(max)',
      'display "ESTAT_IC"',
      "estat ic",
      'display "ESTAT_SUM"',
      "estat summarize",
      'display "ESTAT_VCE"',
      "estat vce",
      'display "MARGINS_XB"',
      "margins, predict(xb)",
      "confirm variable sc1"
    ),
    data = "transport"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-4)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-4)
  expect_manual_output_match(manual_section(res, "ESTAT_IC", "ESTAT_SUM"), "Akaike's information criterion|AIC")
  expect_manual_output_match(manual_section(res, "ESTAT_SUM", "ESTAT_VCE"), "trcost")
  expect_manual_output_match(manual_section(res, "ESTAT_VCE", "MARGINS_XB"), "trcost")
  expect_manual_output_match(manual_section(res, "MARGINS_XB"), "Predictive margins")
})
