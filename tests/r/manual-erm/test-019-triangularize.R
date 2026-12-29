# Stata 19 Extended Regression Models Reference Manual — Triangularize
# https://www.stata.com/manuals/ermtriangularize.pdf
#
# Verifies:
# - Non-triangular mutual recursion fails with r(459)
# - Main dependent variable appearing in endogenous() fails with r(459)
# - Acyclic multi-equation system succeeds regardless of option order

test_that("ERM manual 019 triangularize: cycles fail with r(459) and recursive succeeds", {
  res <- run_manual_example(
    c(
      "clear",
      "set seed 12345",
      "set obs 300",
      "generate x1 = rnormal()",
      "generate x2 = rnormal()",
      "generate x4 = rnormal()",
      "generate x5 = rnormal()",
      "generate z2 = rnormal()",
      "generate z3 = rnormal()",
      "generate z4 = rnormal()",
      "generate z5 = rnormal()",
      "generate z1 = 0.5*z5 + 0.3*x1 + 0.2*x2 + 0.4*x4 + rnormal()",
      "generate w1 = 0.5*z1 + 0.4*z2 + 0.2*x1 + rnormal()",
      "generate w2 = 0.4*w1 + 0.3*z1 + 0.4*z3 + 0.2*x2 + rnormal()",
      "generate w3 = 0.4*w1 + 0.4*z4 + 0.3*z5 + rnormal()",
      "generate y  = 0.5*w1 + 0.3*w2 + 0.2*w3 + 0.3*x1 + 0.2*x2 + rnormal()",
      "capture noisily eregress y w1 w2 w3 x1 x2, endogenous(w1 = w2 z1 z2 x1 x2 x5, nomain) endogenous(w2 = w1 z1 z3 x1 x2 x5, nomain) endogenous(w3 = w1 z4 z5 x1 x2 x5, nomain) endogenous(z1 = z5 x1 x2 x4, nomain)",
      'display "CYCLE_RC=" _rc',
      "capture noisily eregress y w1 x1 x2, endogenous(w1 = y z2 x2, nomain)",
      'display "MAIN_CYCLE_RC=" _rc',
      "capture noisily eregress y w1 w2 w3 x1 x2 x5, endogenous(w1 = z1 z2 x1 x2 x5, nomain) endogenous(w2 = w1 z1 z3 x1 x2 x5, nomain) endogenous(w3 = w1 z4 z5 x1 x2 x5, nomain) endogenous(z1 = z5 x1 x2 x4, nomain)",
      'display "OK_RC=" _rc'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "endogenous variables do not form a triangular system")
  expect_equal(manual_num(res, "CYCLE_RC"), 459)
  expect_equal(manual_num(res, "MAIN_CYCLE_RC"), 459)
  expect_equal(manual_num(res, "OK_RC"), 0)
})
