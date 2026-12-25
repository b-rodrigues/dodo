# Stata 19 Base Reference Manual — hetprobit
# https://www.stata.com/manuals/rhetprobit.pdf
#
# Example 1 generates simulated data and fits a heteroskedastic probit model:
#   set obs 1000
#   set seed 1234567
#   generate x = 1-2*runiform()
#   generate xhet = runiform()
#   generate sigma = exp(1.5*xhet)
#   generate p = normal((0.3+2*x)/sigma)
#   generate y = cond(runiform()<=p,1,0)
#   hetprobit y x, het(xhet)
#
# Example 2 reestimates the same model with robust standard errors:
#   hetprobit y x, het(xhet) vce(robust) nolog

test_that("hetprobit: manual examples 1-2 heteroskedastic probit and robust errors", {
  res <- run_manual_example(
    c(
      "set obs 1000",
      "set seed 1234567",
      "generate x = 1-2*runiform()",
      "generate xhet = runiform()",
      "generate sigma = exp(1.5*xhet)",
      "generate p = normal((0.3+2*x)/sigma)",
      "generate y = cond(runiform()<=p,1,0)",
      "hetprobit y x, het(xhet)",
      'display "E_N=" e(N)',
      'display "E_LL=" e(ll)',
      'display "E_CHI2=" e(chi2)',
      'display "E_CHI2C=" e(chi2_c)',
      "hetprobit y x, het(xhet) vce(robust) nolog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Heteroskedastic probit model\\s+Number of obs\\s+=\\s+1,000")
  expect_manual_output_match(res, "Zero outcomes\\s+=\\s+451")
  expect_manual_output_match(res, "Nonzero outcomes\\s+=\\s+549")
  expect_manual_output_match(res, "Wald chi2\\(1\\)\\s+=\\s+54\\.20")
  expect_manual_output_match(res, "Log likelihood = -600\\.01521?\\s+Prob > chi2\\s+=\\s+0\\.0000")

  expect_manual_output_match(res, "x\\s+1\\.782479\\s+\\.2421117\\s+7\\.36\\s+0\\.000\\s+1\\.307949\\s+2\\.257009")
  expect_manual_output_match(res, "_cons\\s+\\.3140616\\s+\\.0871121\\s+3\\.61\\s+0\\.000\\s+\\.1433249\\s+\\.4847982")
  expect_manual_output_match(res, "xhet\\s+1\\.31152\\s+\\.3011689\\s+4\\.35\\s+0\\.000\\s+\\.7212402\\s+1\\.901801")
  expect_manual_output_match(res, "LR test of lnsigma=0: chi2\\(1\\) = 20\\.69\\s+Prob > chi2 = 0\\.0000")

  expect_manual_output_match(res, "Heteroskedastic probit model\\s+Number of obs\\s+=\\s+1,000")
  expect_manual_output_match(res, "Wald chi2\\(1\\)\\s+=\\s+50\\.49")
  expect_manual_output_match(res, "Log pseudolikelihood = -600\\.01521?\\s+Prob > chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Robust")
  expect_manual_output_match(res, "x\\s+1\\.782479\\s+\\.2508447\\s+7\\.11\\s+0\\.000\\s+1\\.290832\\s+2\\.274126")
  expect_manual_output_match(res, "_cons\\s+\\.3140616\\s+\\.087195\\s+3\\.60\\s+0\\.000\\s+\\.1431625\\s+\\.4849607")
  expect_manual_output_match(res, "xhet\\s+1\\.31152\\s+\\.3059137\\s+4\\.29\\s+0\\.000\\s+\\.7119406\\s+1\\.9111")
  expect_manual_output_match(res, "Wald test of lnsigma=0: chi2\\(1\\) = 18\\.38\\s+Prob > chi2 = 0\\.0000")

  expect_equal(manual_num(res, "E_N"), 1000)
  expect_equal(manual_num(res, "E_LL"), -600.0152, tolerance = 5e-5)
  expect_equal(manual_num(res, "E_CHI2"), 54.20, tolerance = 0.005)
  expect_equal(manual_num(res, "E_CHI2C"), 20.69, tolerance = 0.005)
})
