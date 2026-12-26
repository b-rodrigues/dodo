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
  expect_manual_output_match(res, "mpg\\s+-\\.1039503\\s+\\.0515689\\s+-2\\.02\\s+0\\.044\\s+-\\.2050235\\s+-\\.0028772")
  expect_manual_output_match(res, "weight\\s+-\\.0023355\\s+\\.0005661\\s+-4\\.13\\s+0\\.000\\s+-\\.003445\\s+-\\.0012261")
  expect_manual_output_match(res, "_cons\\s+8\\.275464\\s+2\\.554142\\s+3\\.24\\s+0\\.001\\s+3\\.269438\\s+13\\.28149")
})
