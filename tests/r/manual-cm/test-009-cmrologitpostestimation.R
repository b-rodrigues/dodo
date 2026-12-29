# Stata 19 Choice Models Reference Manual — cmrologit postestimation
# https://www.stata.com/manuals/cmcmrologitpostestimation.pdf
#
# Note: The PDF entry contains no worked `. ` examples; these tests verify the
# documented predict (pr, xb, stdp) and estat (ic, summarize, vce) contracts on
# the evignet dataset from [CM] cmrologit.

test_that("CM manual 009 cmrologit postestimation: predict pr/xb/stdp and estat", {
  res <- run_manual_example(
    c(
      'use "evignet.dta", clear',
      "cmset caseid, noalternatives",
      "quietly cmrologit pref i.female age i.grades i.edufit i.workexp i.boardexp if job==1",
      "predict p_pr if e(sample), pr",
      "predict p_xb if e(sample), xb",
      "predict p_se if e(sample), stdp",
      "bysort caseid: egen p_sum = total(p_pr) if e(sample)",
      "gen double exp_xb = exp(p_xb) if e(sample)",
      "bysort caseid: egen denom = total(exp_xb) if e(sample)",
      "gen double p_diff = abs(p_pr - exp_xb/denom) if e(sample)",
      "summarize p_sum if e(sample)",
      'display "PSUM_MIN=" %12.8f r(min)',
      'display "PSUM_MAX=" %12.8f r(max)',
      "summarize p_diff if e(sample)",
      'display "PDIFF_MAX=" %12.8f r(max)',
      "summarize p_se if e(sample)",
      'display "PSE_MIN=" %12.8f r(min)',
      'display "ESTAT_IC"',
      "estat ic",
      'display "ESTAT_SUM"',
      "estat summarize",
      'display "ESTAT_VCE"',
      "estat vce"
    ),
    data = "evignet"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PSUM_MIN", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PSUM_MAX", 1.0, tol = 1e-6)
  expect_manual_num_approx(res, "PDIFF_MAX", 0.0, tol = 1e-6)
  expect_true(manual_num(res, "PSE_MIN") > 0)
  expect_manual_output_match(manual_section(res, "ESTAT_IC", "ESTAT_SUM"), "Akaike's information criterion|AIC")
  expect_manual_output_match(manual_section(res, "ESTAT_SUM", "ESTAT_VCE"), "age")
  expect_manual_output_match(manual_section(res, "ESTAT_VCE"), "age")
})
