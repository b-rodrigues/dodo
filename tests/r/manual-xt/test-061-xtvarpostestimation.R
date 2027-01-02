# Manual reference: Stata 19 [XT] xtvar postestimation
# Official PDF: https://www.stata.com/manuals/xtxtvarpostestimation.pdf
#
# Postestimation tools after xtvar: predict (xb [default], xbu, u, e;
# equation(eqspec)), xtvarsoc (lag-order selection or instrument selection via
# stored estimates namelist), vargranger, varstable, varwle, and irf suite
# (simple/orthogonalized/cumulative IRFs; delta-method SEs by default, optional
# bs cluster bootstrap over panels).
# Andrews & Lu (2001) MMSC formulas (based on Hansen's J and overid df d):
#   MMSC-AIC  = J - 2*d
#   MMSC-BIC  = J - d * ln(N)
#   MMSC-HQIC = J - 2*d * ln(ln(N))
# Special display codes: NFR (.r in r(results)) when final weight matrix is not
# full rank; JI (.j in r(results)) when model is just identified.
# Note: predict has no worked numerical example in Remarks and examples;
# vargranger/varstable/varwle/irf and lag-order xtvarsoc are tested in
# test-060-xtvar.R.

test_that("[XT] xtvar postestimation Example 1: choosing an instrument specification with xtvarsoc", {
  code <- '
use "swedishgov.dta", clear
quietly xtvar expenditures revenues grants, lags(4) maxldep(2)
estimates title: "lags(4), maxldep(2)"
estimates store ldep_2
quietly xtvar expenditures revenues grants, lags(4) maxldep(3)
estimates title: "lags(4), maxldep(3)"
estimates store ldep_3
quietly xtvar expenditures revenues grants, lags(4) maxldep(4)
estimates title: "lags(4), maxldep(4)"
estimates store ldep_4
display "===EX1==="
xtvarsoc ldep_2 ldep_3 ldep_4
matrix RES = r(results)
display "R_ROWS=" rowsof(RES)
display "===END==="
'
  res <- run_manual_example(code, data = c("swedishgov"))
  ex1 <- manual_section(res, "===EX1===", "===END===")

  expect_manual_output_match(ex1, "Model- and moment-selection criteria")
  expect_manual_row_approx(
    ex1, "^\\s*1\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 72, 38.80, 36, 0.345, -33.199, -211.98, -100.95), tol = 1e-2, label = "est 1 ldep_2"
  )
  expect_manual_row_approx(
    ex1, "^\\s*2\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 108, 101.02, 72, 0.014, -42.976, -400.53, -178.49), tol = 1e-2, label = "est 2 ldep_3"
  )
  expect_manual_row_approx(
    ex1, "^\\s*3\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1060, 144, 147.46, 108, 0.007, -68.544, -604.87, -271.81), tol = 1e-2, label = "est 3 ldep_4"
  )
  expect_manual_output_match(ex1, "-68\\.544\\*")
  expect_manual_output_match(ex1, "-604\\.87\\*")
  expect_manual_output_match(ex1, "-271\\.81\\*")
  expect_manual_output_match(ex1, "\\* indicates minimum value within column\\.")

  expect_manual_output_match(ex1, "^\\s*1\\s*(?:[|│]\\s*)?ldep_2\\s+lags\\(4\\),\\s*maxldep\\(2\\)")
  expect_manual_output_match(ex1, "^\\s*2\\s*(?:[|│]\\s*)?ldep_3\\s+lags\\(4\\),\\s*maxldep\\(3\\)")
  expect_manual_output_match(ex1, "^\\s*3\\s*(?:[|│]\\s*)?ldep_4\\s+lags\\(4\\),\\s*maxldep\\(4\\)")
  expect_manual_num_approx(ex1, "R_ROWS", 3, tol = 0)
})
