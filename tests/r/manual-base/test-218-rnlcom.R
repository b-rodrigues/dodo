# Stata 19 Base Reference Manual — nlcom
# https://www.stata.com/manuals/rnlcom.pdf
#
# Example 1:
#   use "trafint.dta"
#   summarize accidents
#   nbreg accidents
#   nbreg, coeflegend
#   nlcom (p:1/(1 + exp(_b[/lnalpha] + _b[_cons]))) (r:exp(-_b[/lnalpha]))

test_that("nlcom: manual example output", {
  res <- run_manual_example(
    c(
      'use "trafint.dta", clear',
      "summarize accidents",
      "nbreg accidents",
      "nbreg, coeflegend",
      "nlcom (p:1/(1 + exp(_b[/lnalpha] + _b[_cons]))) (r:exp(-_b[/lnalpha]))"
    ),
    data = c("trafint")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p:\\s+1/\\(1 \\+ exp\\(_b\\[/lnalpha\\] \\+ _b\\[_cons\\]\\)\\)")
  expect_manual_output_match(res, "r:\\s+exp\\(-_b\\[/lnalpha\\]\\)")
  expect_manual_output_match(res, "p\\s+\\.0591157\\s+\\.0292857\\s+2\\.02\\s+0\\.044\\s+\\.0017168\\s+\\.1165146")
  expect_manual_output_match(res, "r\\s+\\.8691474\\s+\\.3639248\\s+2\\.39\\s+0\\.017\\s+\\.1558679\\s+1\\.582427")
})
