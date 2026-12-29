# Stata 19 Extended Regression Models Reference Manual — predict treatment
# https://www.stata.com/manuals/ermpredicttreatment.pdf

test_that("ERM manual 018 predicttreatment: multi-newvar, tlevel(), #k, and outlevel()", {
  res <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      "eprobit attack age bmi, entreat(exintensity = bmi i.gym) vce(robust)",
      "predict double te2 te3, te",
      "predict double te2_alt, te tlevel(#2)",
      "predict double te3_alt, te tlevel(#3)",
      "predict double te3_val, te tlevel(2)",
      "predict double tet2 tet3, tet",
      "predict double tet2_alt, tet tlevel(#2)",
      "predict double tet3_alt, tet tlevel(#3)",
      "predict double pom1 pom2 pom3, pomean",
      "predict double pom2_alt, pomean tlevel(#2)",
      "generate double d1 = abs(te2 - te2_alt)",
      "generate double d2 = abs(te3 - te3_alt)",
      "generate double d3 = abs(te3 - te3_val)",
      "generate double d4 = abs(tet2 - tet2_alt)",
      "generate double d5 = abs(tet3 - tet3_alt)",
      "generate double d6 = abs(pom2 - pom2_alt)",
      "summarize d1",
      'display "D1=" %16.10g r(max)',
      "summarize d2",
      'display "D2=" %16.10g r(max)',
      "summarize d3",
      'display "D3=" %16.10g r(max)',
      "summarize d4",
      'display "D4=" %16.10g r(max)',
      "summarize d5",
      'display "D5=" %16.10g r(max)',
      "summarize d6",
      'display "D6=" %16.10g r(max)'
    ),
    data = "heartsm"
  )

  expect_identical(res$status, 0L, info = res$output)
  for (tag in c("D1", "D2", "D3", "D4", "D5", "D6")) {
    expect_manual_num_approx(res, tag, 0, tol = 1e-8)
  }
})
