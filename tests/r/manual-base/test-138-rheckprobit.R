# Stata 19 Base Reference Manual — heckprobit
# https://www.stata.com/manuals/rheckprobit.pdf
#
# Example 1 fits a probit selection model on school.dta:
#   heckprobit private years logptax, select(vote=years loginc logptax)
#
# Example 2 adds robust standard errors and suppresses iteration logs:
#   heckprobit private years logptax, sel(vote=years loginc logptax) vce(robust) nolog

test_that("heckprobit: manual example 1 probit model with sample selection", {
  res <- run_manual_example(
    c(
      'use "school.dta", clear',
      "heckprobit private years logptax, select(vote=years loginc logptax)",
      'display "E_N=" e(N)',
      'display "E_NSEL=" e(N_selected)',
      'display "E_NNONSEL=" e(N_nonselected)',
      'display "E_RHO=" e(rho)',
      'display "E_LL=" e(ll)'
    ),
    data = "school"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Probit model with sample selection\\s+Number of obs\\s+=\\s+95")
  expect_manual_output_match(res, "Selected\\s+=\\s+59")
  expect_manual_output_match(res, "Nonselected =\\s+36")
  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+1\\.04")
  expect_manual_output_match(res, "Log likelihood = -74\\.24497\\s+Prob > chi2\\s+=\\s+0\\.5935")

  expect_manual_output_match(res, "private")
  expect_manual_output_match(res, "years\\s+-\\s*\\.1142596\\s+\\.1461715\\s+-0\\.78\\s+0\\.434\\s+-\\s*\\.4007505\\s+\\.1722313")
  expect_manual_output_match(res, "logptax\\s+\\.3516101\\s+1\\.016483\\s+0\\.35\\s+0\\.729\\s+-\\s*1\\.64066\\s+2\\.34388")
  expect_manual_output_match(res, "_cons\\s+-\\s*2\\.780667\\s+6\\.905827\\s+-0\\.40\\s+0\\.687\\s+-\\s*16\\.31584\\s+10\\.75451")

  expect_manual_output_match(res, "vote")
  expect_manual_output_match(res, "years\\s+-\\s*\\.0167511\\s+\\.0147735\\s+-1\\.13\\s+0\\.257\\s+-\\s*\\.0457067\\s+\\.0122045")
  expect_manual_output_match(res, "loginc\\s+\\.9923023\\s+\\.4430008\\s+2\\.24\\s+0\\.025\\s+\\.1240368\\s+1\\.860568")
  expect_manual_output_match(res, "logptax\\s+-\\s*1\\.278783\\s+\\.5717545\\s+-2\\.24\\s+0\\.025\\s+-\\s*2\\.399401\\s+-\\s*\\.1581646")
  expect_manual_output_match(res, "_cons\\s+-\\s*\\.5458205\\s+4\\.070417\\s+-0\\.13\\s+0\\.893\\s+-\\s*8\\.523692\\s+7\\.432051")

  expect_manual_output_match(res, "/athrho\\s+-\\s*\\.8663164\\s+1\\.450017\\s+-0\\.60\\s+0\\.550\\s+-\\s*3\\.708298\\s+1\\.975665")
  expect_manual_output_match(res, "rho\\s+-\\s*\\.6994978\\s+\\.7405281\\s+-\\s*\\.9987983\\s+\\.9622674")
  expect_manual_output_match(res, "LR test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 0\\.27\\s+Prob > chi2 = 0\\.6020")

  expect_equal(manual_num(res, "E_N"), 95)
  expect_equal(manual_num(res, "E_NSEL"), 59)
  expect_equal(manual_num(res, "E_NNONSEL"), 36)
  expect_equal(manual_num(res, "E_RHO"), -0.6994978, tolerance = 5e-7)
  expect_equal(manual_num(res, "E_LL"), -74.24497, tolerance = 5e-5)
})

test_that("heckprobit: manual example 2 robust standard errors without iteration log", {
  res <- run_manual_example(
    c(
      'use "school.dta", clear',
      "heckprobit private years logptax, sel(vote=years loginc logptax) vce(robust) nolog"
    ),
    data = "school"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Wald chi2\\(2\\)\\s+=\\s+2\\.55")
  expect_manual_output_match(res, "Log pseudolikelihood = -74\\.24497\\s+Prob > chi2\\s+=\\s+0\\.2798")
  expect_manual_output_match(res, "Robust")
  expect_manual_output_match(res, "years\\s+-\\s*\\.1142596\\s+\\.1113968\\s+-1\\.03\\s+0\\.305\\s+-\\s*\\.3325934\\s+\\.1040741")
  expect_manual_output_match(res, "logptax\\s+\\.3516101\\s+\\.7358211\\s+0\\.48\\s+0\\.633\\s+-\\s*1\\.090573\\s+1\\.793793")
  expect_manual_output_match(res, "loginc\\s+\\.9923023\\s+\\.4228042\\s+2\\.35\\s+0\\.019\\s+\\.1636213\\s+1\\.820983")
  expect_manual_output_match(res, "rho\\s+-\\s*\\.6994978\\s+\\.8327621\\s+-\\s*\\.9994078\\s+\\.9812312")
  expect_manual_output_match(res, "Wald test of indep\\. eqns\\. \\(rho = 0\\): chi2\\(1\\) = 0\\.28\\s+Prob > chi2 = 0\\.5952")
})

test_that("heckprobit: R oracle validates school selection counts and columns", {
  s <- as.data.frame(haven::read_dta(manual_data_path("school")))
  expect_equal(dim(s), c(95, 11))
  expect_equal(sum(s$vote == 1), 59)
  expect_equal(sum(s$vote == 0), 36)
  expect_true(all(c("private", "years", "logptax", "loginc") %in% names(s)))
  expect_true(all(s$private %in% c(0, 1)))
})
