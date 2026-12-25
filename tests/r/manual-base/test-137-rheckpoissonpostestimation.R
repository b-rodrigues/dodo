# Stata 19 Base Reference Manual — heckpoisson postestimation
# https://www.stata.com/manuals/rheckpoissonpostestimation.pdf
#
# Example 1 compares predictive margins at observed expenditure and expenditure
# plus one million dollars, then tests the difference in differences:
#   quietly heckpoisson npatents expenditure i.tech,
#       select(applied = expenditure size i.tech)
#   margins i.tech, at(expenditure = generate(expenditure))
#       at(expenditure = generate(expenditure+1)) post
#   lincom (_b[2._at#1.tech] - _b[1._at#1.tech]) -
#       (_b[2._at#0.tech] - _b[1._at#0.tech])

test_that("heckpoisson postestimation: manual example 1 margins and lincom differences", {
  res <- run_manual_example(
    c(
      'use "patent.dta", clear',
      "quietly heckpoisson npatents expenditure i.tech, select(applied = expenditure size i.tech)",
      "margins i.tech, at(expenditure = generate(expenditure)) at(expenditure = generate(expenditure+1)) post",
      "lincom (_b[2._at#1.tech] - _b[1._at#1.tech]) - (_b[2._at#0.tech] - _b[1._at#0.tech])"
    ),
    data = "patent"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 10,000")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Predicted number of events, predict\\(\\)")
  expect_manual_output_match(res, "1\\._at: expenditure =\\s+expenditure")
  expect_manual_output_match(res, "2\\._at: expenditure = expenditure\\+1")

  expect_manual_output_match(res, "Non-IT se\\.\\.\\s+1\\.276213\\s+\\.0556644\\s+22\\.93\\s+0\\.000\\s+1\\.167112\\s+1\\.385313")
  expect_manual_output_match(res, "1#IT sector\\s+2\\.287013\\s+\\.080119\\s+28\\.55\\s+0\\.000\\s+2\\.129983\\s+2\\.444044")
  expect_manual_output_match(res, "Non-IT se\\.\\.\\s+2\\.099539\\s+\\.131364\\s+15\\.98\\s+0\\.000\\s+1\\.84207\\s+2\\.357007")
  expect_manual_output_match(res, "2#IT sector\\s+3\\.76244\\s+\\.2226221\\s+16\\.90\\s+0\\.000\\s+3\\.326109\\s+4\\.198771")

  expect_manual_output_match(res, "\\( 1\\)\\s+1bn\\._at#0bn\\.tech - 1bn\\._at#1\\.tech - 2\\._at#0bn\\.tech \\+ 2\\._at#1\\.tech = 0")
  expect_manual_output_match(res, "\\(1\\)\\s+\\.6521006\\s+\\.0917299\\s+7\\.11\\s+0\\.000\\s+\\.4723134\\s+\\.8318878")
})

test_that("heckpoisson postestimation: R oracle validates patent selection structure", {
  p <- as.data.frame(haven::read_dta(manual_data_path("patent")))
  expect_equal(sum(p$applied == 0, na.rm = TRUE), 4425)
  expect_equal(sum(p$applied == 1, na.rm = TRUE), 5575)
  expect_equal(sum(p$tech == 1, na.rm = TRUE) > 0, TRUE)
  expect_equal(all(p$npatents[!is.na(p$npatents)] >= 0), TRUE)
})
