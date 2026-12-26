# Stata 19 Base Reference Manual — nl
# https://www.stata.com/manuals/rnl.pdf
#
# Example 1 & substitutable expression program (nlces):
#   use "production.dta"
#   summarize lnoutput, meanonly
#   local b0 = round(r(mean),.1)
#   di "b0 = `b0'"
#   nl (lnoutput = {b0=`b0'} - ln({capital:} + {labor:})/{rho=1}),
#       define(capital:{delta=0.5}*capital^(-{rho}))
#       define(labor:(1 - {delta})*labor^(-{rho}))
#   nlcom (1/(1 + _b[/rho]))
#   program nlces, rclass ... end
#   use "production.dta", clear
#   nlces lnoutput capital labor
#   return list
#   nl ces: lnoutput capital labor

test_that("nl: manual example output", {
  res <- run_manual_example(
    c(
      'use "production.dta", clear',
      "summarize lnoutput, meanonly",
      "local b0 = round(r(mean), .1)",
      'di "b0 = `b0\'"',
      "nl (lnoutput = {b0=`b0'} - ln({capital:} + {labor:})/{rho=1}), define(capital:{delta=0.5}*capital^(-{rho})) define(labor:(1 - {delta})*labor^(-{rho}))",
      "nlcom (1/(1 + _b[/rho]))",
      "program nlces, rclass",
      "    version 19",
      "    syntax varlist(min=3 max=3) [if]",
      "    local logout : word 1 of `varlist'",
      "    local capital : word 2 of `varlist'",
      "    local labor : word 3 of `varlist'",
      "    tempvar y",
      "    generate double `y' = `logout' + ln(0.5*`capital'^-1 + 0.5*`labor'^-1)",
      "    summarize `y' `if', meanonly",
      "    local b0val = r(mean)",
      '    local capterm "{delta=0.5}*`capital\'^(-1*{rho})"',
      '    local labterm "(1-{delta})*`labor\'^(-1*{rho})"',
      '    local term2 "1/{rho=1}*ln(`capterm\' + `labterm\')"',
      '    return local eq "`logout\' = {b0=`b0val\'} - `term2\'"',
      '    return local title "CES ftn., ln Q=`logout\', K=`capital\', L=`labor\'"',
      "end",
      'use "production.dta", clear',
      "nlces lnoutput capital labor",
      "return list",
      "nl ces: lnoutput capital labor"
    ),
    data = c("production")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*b0 = 3\\s*$")
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+100")
  expect_manual_output_match(res, "Model\\s*\\|\\s*91\\.144992\\s+2\\s+45\\.5724962\\s+R-squared\\s+=\\s+0\\.7563")
  expect_manual_output_match(res, "Residual\\s*\\|\\s*29\\.365806\\s+97\\s+\\.302740263\\s+Adj\\s+R-squared\\s+=\\s+0\\.7513")
  # Approx (1e-4): nonlinear least-squares convergence tolerance vs Stata.
  expect_manual_row_approx(res, "^\\s*/b0\\s*\\|\\s*", c(3.792143, 0.0996809, 38.04, 0.000, 3.594303, 3.989982), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/delta\\s*\\|\\s*", c(0.4823479, 0.0519785, 9.28, 0.000, 0.379185, 0.5855109), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*/rho\\s*\\|\\s*", c(1.386944, 0.4725595, 2.93, 0.004, 0.4490446, 2.324844), tol = 2e-4)
  expect_manual_row_approx(res, "^\\s*_nl_1\\s+", c(0.4189457, 0.0829415, 5.05, 0.000, 0.2563833, 0.581508), tol = 1e-4)
  expect_manual_output_match(res, "CES ftn\\., ln Q=lnoutput, K=capital, L=labor")
})
