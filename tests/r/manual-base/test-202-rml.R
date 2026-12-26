# Stata 19 Base Reference Manual — ml
# https://www.stata.com/manuals/rml.pdf
#
# Example 1:
#   program myprobit
#     version 19
#     args lnf theta1
#     quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1
#     quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0
#   end
#   use "auto.dta"
#   ml model lf myprobit (foreign = mpg weight)
#   ml maximize

test_that("ml: manual example output", {
  res <- run_manual_example(
    c(
      "program myprobit",
      "    version 19",
      "    args lnf theta1",
      "    quietly replace `lnf' = ln(normal(`theta1')) if $ML_y1==1",
      "    quietly replace `lnf' = ln(normal(-`theta1')) if $ML_y1==0",
      "end",
      'use "auto.dta", clear',
      "ml model lf myprobit (foreign = mpg weight)",
      "ml maximize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "Wald\\s+chi2\\(2\\)\\s+=\\s+20\\.75")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-26\\.844189")
  # Approx (1e-4): ml optimizer stopping tolerance vs Stata.
  expect_manual_row_approx(res, "^\\s*mpg\\s*\\|", c(-0.1039503, 0.0515689, -2.02, 0.044, -0.2050235, -0.0028772), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*weight\\s*\\|", c(-0.0023355, 0.0005661, -4.13, 0.000, -0.003445, -0.0012261), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*_cons\\s*\\|", c(8.275464, 2.554142, 3.24, 0.001, 3.269438, 13.28149), tol = 1e-4)
})
