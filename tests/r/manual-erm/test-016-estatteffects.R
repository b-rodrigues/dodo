# Stata 19 Extended Regression Models Reference Manual — estat teffects
# https://www.stata.com/manuals/ermestatteffects.pdf

test_that("ERM manual 016 estatteffects: ate, atet, pomean, tlevel, outlevel, subpop, and r() contract", {
  res <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      "eprobit attack age bmi, entreat(exintensity = bmi i.gym) vce(robust)",
      'display "TL_BEGIN"',
      "estat teffects, tlevel(2)",
      'display "R_VCE=" r(vce)',
      'display "R_VCETYPE=" r(vcetype)',
      "matrix rb = r(b)",
      "matrix rV = r(V)",
      "matrix rt = r(table)",
      'display "RB_COLS=" %12.0f colsof(rb)',
      'display "RV_ROWS=" %12.0f rowsof(rV)',
      'display "RT_ROWS=" %12.0f rowsof(rt)',
      'display "SUB_BEGIN"',
      "estat teffects, atet subpop(if exintensity == 2)",
      'use "womenhlth.dta", clear',
      "eoprobit health i.exercise grade, entreat(insured = grade i.workschool) vce(robust)",
      'display "OL_BEGIN"',
      "estat teffects, outlevel(1 5)"
    ),
    data = c("heartsm", "womenhlth")
  )

  expect_identical(res$status, 0L, info = res$output)

  tl <- manual_section(res, "TL_BEGIN", "SUB_BEGIN")
  expect_manual_row_approx(tl, "None\\)", c(-0.2582709, 0.0965797), tol = 3e-3, label = "estat tlevel(2)")
  expect_equal(manual_tag(res, "R_VCE"), "unconditional")
  expect_equal(manual_tag(res, "R_VCETYPE"), "Unconditional")
  expect_equal(manual_num(res, "RB_COLS"), 1)
  expect_equal(manual_num(res, "RV_ROWS"), 1)
  expect_equal(manual_num(res, "RT_ROWS"), 9)

  sub <- manual_section(res, "SUB_BEGIN", "OL_BEGIN")
  expect_manual_output_match(sub, "ATET")
  expect_manual_output_match(sub, "Subpop\\. no\\. obs")

  ol <- manual_section(res, "OL_BEGIN")
  expect_manual_output_match(ol, "ATE_Pr1")
  expect_manual_output_match(ol, "ATE_Pr5")
  expect_manual_output_no_match(ol, "ATE_Pr3")
})
