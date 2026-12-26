# Stata 19 Base Reference Manual — vwls
# https://www.stata.com/manuals/rvwls.pdf
#
#   use "vwlsxmpl.dta"
#   list
#   regress y x [aweight=s^(-2)]
#   vwls y x, sd(s)

test_that("vwls: manual example output", {
  res <- run_manual_example(
    c(
      "use \"vwlsxmpl.dta\"",
      "list",
      "regress y x [aweight=s^(-2)]",
      "vwls y x, sd(s)"
    )
    , data = c("vwlsxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+22\\.6310183\\s+1\\s+22\\.6310183\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+\\.193355117\\s+6\\s+\\.032225853\\s+R-squared\\s+=\\s+0\\.9915")
  expect_manual_output_match(res, "x\\s+\\.9824683\\s+\\.0370739\\s+26\\.50\\s+0\\.000\\s+\\.8917517\\s+1\\.073185")
  expect_manual_output_match(res, "_cons\\s+\\.1138554\\s+\\.1120078\\s+1\\.02\\s+0\\.349\\s+-\\.1602179\\s+\\.3879288")
  expect_manual_output_match(res, "Variance-weighted least-squares regression\\s+Number of obs\\s*=\\s*8")
  expect_manual_output_match(res, "Goodness-of-fit chi2\\(6\\)\\s*=\\s*0\\.28\\s+Model chi2\\(1\\)\\s*=\\s*33\\.24")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.9996\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "x\\s+\\.9824683\\s+\\.170409\\s+5\\.77\\s+0\\.000\\s+\\.6484728\\s+1\\.316464")
  expect_manual_output_match(res, "_cons\\s+\\.1138554\\s+\\.51484\\s+0\\.22\\s+0\\.825\\s+-\\.8952124\\s+1\\.122923")
})

