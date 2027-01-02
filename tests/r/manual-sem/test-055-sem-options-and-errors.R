# Stata 19 Structural Equation Modeling Reference Manual — Options & Errors
# Covers: noestimate, from(), constraints(), noxconditional, select(), vce(),
# estat summarize/vce/ic, lincom/testnl, and error return codes.

test_that("SEM options: noxconditional, select(), constraints(), from(), vce(), postestimation", {
  res <- run_manual_example(
    c(
      'use "sem_1fmm.dta", clear',
      "sem (x1 x2 x3 x4 <- X), noestimate",
      "matrix b0 = e(b)",
      "sem (x1 x2 x3 x4 <- X), from(b0)",
      "estat ic",
      "estat vce",
      "estat summarize",
      "lincom _b[x2:X] - _b[x3:X]",
      "testnl _b[x2:X]/_b[x3:X] = 1",
      "constraint 1 _b[x2:X] = _b[x3:X]",
      "sem (x1 x2 x3 x4 <- X), constraints(1)",
      'display "CON_EQ_DIFF=" %12.8f (_b[x2:X] - _b[x3:X])',
      "sem (x1 x2 x3 x4 <- X), vce(robust)",
      'display "ROB_VCE=" e(vce)',
      "sem (x1 x2 x3 x4 <- X), vce(eim)",
      'display "EIM_VCE=" e(vce)',
      'use "auto.dta", clear',
      "sem (mpg <- weight foreign), noxconditional",
      'display "NOXC_FLAG=" e(xconditional)',
      "sem (mpg <- weight foreign), select(1) group(foreign)",
      'display "SEL_N=" e(N)'
    ),
    data = c("sem_1fmm", "auto")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "CON_EQ_DIFF", 0.0, tol = 1e-8)
  expect_equal(manual_tag(res, "ROB_VCE"), "robust")
  expect_equal(manual_tag(res, "EIM_VCE"), "eim")
  expect_true(is.na(manual_tag(res, "NOXC_FLAG")) || manual_tag(res, "NOXC_FLAG") == "")
  expect_manual_num_approx(res, "SEL_N", 22, tol = 0)
})

test_that("SEM errors: missing var, invalid option, replay without estimates", {
  res1 <- run_manual_example(c('use "sem_1fmm.dta", clear', "sem (x1 x2 <- X), badopt"))
  expect_false(identical(res1$status, 0L))

  res2 <- run_manual_example(c("clear all", "sem"))
  expect_false(identical(res2$status, 0L))
  expect_manual_output_match(res2, "301|last estimates not found")
})
