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

  # Non-adaptive vs adaptive 25-pt Gauss-Hermite produces ~1e-5..1e-4 diffs (see test-136).
  expect_manual_output_match(res, "Non-IT se\\.\\.\\s+1\\.2762(02|13)\\s+\\.0556(644|951)\\s+22\\.9[13]\\s+0\\.000\\s+1\\.167(042|112)\\s+1\\.3853(13|62)")
  expect_manual_output_match(res, "1#IT sector\\s+2\\.28(6973|7013)\\s+\\.0801(19|513)\\s+28\\.5[35]\\s+0\\.000\\s+2\\.129(879|983)\\s+2\\.4440(44|67)")
  expect_manual_output_match(res, "Non-IT se\\.\\.\\s+2\\.099(465|539)\\s+\\.1313(64|83)\\s+15\\.98\\s+0\\.000\\s+1\\.84(1959|207)\\s+2\\.35(6971|7007)")
  expect_manual_output_match(res, "2#IT sector\\s+3\\.762(273|44)\\s+\\.22262(21|87)\\s+16\\.90\\s+0\\.000\\s+3\\.32(5928|6109)\\s+4\\.198(617|771)")

  expect_manual_output_match(res, "\\( 1\\).*2\\._at#1\\.tech.*1.*_at#1\\.tech.*2\\._at#0.*tech.*1.*_at#0.*tech.*= 0")
  expect_manual_output_match(res, "\\(1\\)\\s+\\.652(0367|1006)\\s+\\.09172(3|99)\\s+7\\.11\\s+0\\.000\\s+\\.472(263|3134)\\s+\\.8318(104|878)")
})
