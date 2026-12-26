# Stata 19 Base Reference Manual — logitpostestimation
# https://www.stata.com/manuals/rlogitpostestimation.pdf
#
# Example 1:
#   use "repair.dta"
#   logit foreign b3.repair
#   predict p
#   summarize foreign p
#   predict p2, rules
#   summarize foreign p p2
#   predict p3, asif
#   summarize foreign p p2 p3
#
# Example 2:
#   use "lbw.dta", clear
#   logit low age i.race i.smoke ptl i.ht i.ui
#   margins r.smoke, contrast
#   margins r.smoke, contrast at(age=25)

test_that("logitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"repair.dta\"",
      "logit foreign b3.repair",
      "predict p",
      "summarize foreign p",
      "predict p2, rules",
      "summarize foreign p p2",
      "predict p3, asif",
      "summarize foreign p p2 p3"
    )
    , data = c("repair")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "foreign\\s+58\\s+\\.2068966\\s+\\.4086186\\s+0\\s+1")
  expect_manual_output_match(res, "p\\s+48\\s+\\.25\\s+\\.1956984\\s+\\.1\\s+\\.5")
  expect_manual_output_match(res, "p2\\s+58\\s+\\.2068966\\s+\\.2016268\\s+0\\s+\\.5")
  # Approx (1e-6): last-digit rounding (.2931034 vs .2931035).
  expect_manual_row_approx(res, "^\\s*p3\\s+", c(58, 0.2931035, 0.2016268, 0.1, 0.5), tol = 1e-6)
})

test_that("logitpostestimation: example 2 predictive margins and contrasts", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logit low age i.race i.smoke ptl i.ht i.ui",
      "margins r.smoke, contrast",
      "margins r.smoke, contrast at(age=25)"
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # logit low age i.race i.smoke ptl i.ht i.ui (p. 6)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "LR\\s+chi2\\(7\\)\\s+=\\s+27\\.86")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0002")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-103\\.40384\\s+Pseudo\\s+R2\\s+=\\s+0\\.1187")
  expect_manual_output_match(res, "^\\s*age\\s+-\\.0403293\\s+\\.0357127\\s+-1\\.13\\s+0\\.259\\s+-\\.1103249\\s+\\.0296663")
  expect_manual_output_match(res, "^\\s*Black\\s+1\\.009436\\s+\\.5025122\\s+2\\.01\\s+0\\.045\\s+\\.0245302\\s+1\\.994342")
  expect_manual_output_match(res, "^\\s*Other\\s+1\\.001908\\s+\\.4248342\\s+2\\.36\\s+0\\.018\\s+\\.1692485\\s+1\\.834568")
  expect_manual_output_match(res, "^\\s*Smoker\\s+\\.9631876\\s+\\.3904357\\s+2\\.47\\s+0\\.014\\s+\\.1979477\\s+1\\.728427")
  expect_manual_output_match(res, "^\\s*ptl\\s+\\.6288678\\s+\\.3399067\\s+1\\.85\\s+0\\.064\\s+-\\.0373371\\s+1\\.295073")
  # Dodo splits binary factor vars as header `ht`/`ui` + level row `1` (same convention as test-178-rlogistic.R).
  expect_manual_output_match(res, "^\\s*ht\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s+1\\.358142\\s+\\.6289555\\s+2\\.16\\s+0\\.031\\s+\\.125412\\s+2\\.590872")
  expect_manual_output_match(res, "^\\s*ui\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s+\\.8001832\\s+\\.4572306\\s+1\\.75\\s+0\\.080\\s+-\\.0959724\\s+1\\.696339")
  expect_manual_output_match(res, "^\\s*_cons\\s+-1\\.184127\\s+\\.9187461\\s+-1\\.29\\s+0\\.197\\s+-2\\.984837\\s+\\.6165818")

  # Both margins calls must emit Stata's predictive-margins contrast header and expression (p. 7)
  hdr_hits <- grep("Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+189", res$lines, perl = TRUE)
  expect_equal(length(hdr_hits), 2L, info = paste("Expected 2 'Contrasts of predictive margins' headers\n", res$output))
  vce_hits <- grep("^\\s*Model\\s+VCE:\\s+OIM\\s*$", res$lines, perl = TRUE)
  expect_equal(length(vce_hits), 2L, info = paste("Expected 2 'Model VCE: OIM' lines\n", res$output))
  expr_hits <- grep("^\\s*Expression:\\s+Pr\\(low\\),\\s+predict\\(\\)\\s*$", res$lines, perl = TRUE)
  expect_equal(length(expr_hits), 2L, info = paste("Expected 2 'Expression: Pr(low), predict()' lines\n", res$output))

  # margins r.smoke, contrast (p. 7)
  expect_manual_output_match(res, "^\\s*smoke\\s+1\\s+6\\.32\\s+0\\.0119")
  expect_manual_output_match(res, "\\(Smoker vs Nonsmoker\\)\\s+\\.1832779\\s+\\.0728814\\s+\\.0404329\\s+\\.3261229")

  # margins r.smoke, contrast at(age=25) (p. 7)
  expect_manual_output_match(res, "^\\s*At:\\s+age\\s+=\\s+25\\s*$")
  expect_manual_output_match(res, "^\\s*smoke\\s+1\\s+6\\.19\\s+0\\.0129")
  expect_manual_output_match(res, "\\(Smoker vs Nonsmoker\\)\\s+\\.1808089\\s+\\.0726777\\s+\\.0383632\\s+\\.3232547")
})

