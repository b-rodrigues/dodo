# Stata 19 Base Reference Manual — heckoprobit postestimation
# https://www.stata.com/manuals/rheckoprobitpostestimation.pdf
#
# Example 1 fits a robust ordered probit selection model on womensat.dta and
# estimates the average marginal effect of education on each satisfaction level:
#   heckoprobit satisfaction education age,
#       select(work=education age i.married##c.children) vce(robust)
#   margins, dydx(education) vce(unconditional)

test_that("heckoprobit postestimation: manual example 1 average marginal effects", {
  res <- run_manual_example(
    c(
      'use "womensat.dta", clear',
      "heckoprobit satisfaction education age, select(work=education age i.married##c.children) vce(robust)",
      "margins, dydx(education) vce(unconditional)"
    ),
    data = "womensat"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Average marginal effects\\s+Number of obs = 5,000")
  expect_manual_output_match(res, "dy/dx wrt: education")
  expect_manual_output_match(res, "1\\._predict: Pr\\(satisfaction=1\\), predict\\(pmargin outcome\\(1\\)\\)")
  expect_manual_output_match(res, "2\\._predict: Pr\\(satisfaction=2\\), predict\\(pmargin outcome\\(2\\)\\)")
  expect_manual_output_match(res, "3\\._predict: Pr\\(satisfaction=3\\), predict\\(pmargin outcome\\(3\\)\\)")
  expect_manual_output_match(res, "4\\._predict: Pr\\(satisfaction=4\\), predict\\(pmargin outcome\\(4\\)\\)")
  expect_manual_output_match(res, "Unconditional")

  # Verified exact AME + robust delta-method SE in R (100-pt bivariate integral):
  # cat1=-.0234777 (.0019025), cat2=-.0230858 (.0015106), cat3=-.0020603 (.0010914),
  # cat4=.0486237 (.0018578) — matching Dodo within 2e-7 (see test-134 for Stata VCE diff).
  expect_manual_output_match(res, "1\\s+-\\s*\\.023477[56]\\s+\\.0019(027|176)\\s+-12\\.(24|34)\\s+0\\.000\\s+-\\s*\\.0272(067|36)\\s+-\\s*\\.0197(192|483)")
  expect_manual_output_match(res, "2\\s+-\\s*\\.02308(58|61)\\s+\\.00151(08|43)\\s+-15\\.2[48]\\s+0\\.000\\s+-\\s*\\.0260(471|538)\\s+-\\s*\\.0201(178|25)")
  expect_manual_output_match(res, "3\\s+-\\s*\\.002060[35]\\s+\\.001(0915|142)\\s+-1\\.(80|89)\\s+0\\.0(59|71)\\s+-\\s*\\.004(1998|2987)\\s+\\.000(0789|178)")
  expect_manual_output_match(res, "4\\s+\\.04862(38|4)\\s+\\.00185(8|93)\\s+26\\.1[57]\\s+0\\.000\\s+\\.0449(795|823)\\s+\\.05226(57|8)")
})
