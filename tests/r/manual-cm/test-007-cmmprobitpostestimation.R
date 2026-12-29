# Stata 19 Choice Models Reference Manual — cmmprobit postestimation
# https://www.stata.com/manuals/cmcmmprobitpostestimation.pdf

test_that("CM manual 007 cmmprobit postestimation: predict, estat correlation, estat covariance", {
  res <- run_manual_example(
    c(
      'use "travel.dta", clear',
      "cmset id mode",
      "quietly cmmprobit choice travelcost termtime, casevars(income)",
      'display "PRED"',
      "predict prob",
      "list id mode prob choice in 1/12, sepby(id)",
      'display "CORR"',
      "estat correlation",
      'display "COV"',
      "estat covariance"
    ),
    data = "travel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sp <- manual_section(res, "PRED", "CORR")
  expect_manual_output_match(sp, "\\(option pr assumed; Pr\\(mode\\)\\)")
  expect_manual_row_approx(sp, "^\\s*1\\.\\s+1\\s+Air\\s+", 0.1491488, tol = 0.008)
  expect_manual_row_approx(sp, "^\\s*2\\.\\s+1\\s+Train\\s+", 0.3291686, tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*3\\.\\s+1\\s+Bus\\s+", 0.1319882, tol = 0.008)
  expect_manual_row_approx(sp, "^\\s*4\\.\\s+1\\s+Car\\s+", 0.3899048, tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*5\\.\\s+2\\s+Air\\s+", 0.2565295, tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*6\\.\\s+2\\s+Train\\s+", 0.2761068, tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*7\\.\\s+2\\s+Bus\\s+", 0.0116262, tol = 0.005)
  expect_manual_row_approx(sp, "^\\s*8\\.\\s+2\\s+Car\\s+", 0.4557356, tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*9\\.\\s+3\\s+Air\\s+", 0.2098824, tol = 0.01)
  expect_manual_row_approx(sp, "^\\s*10\\.\\s+3\\s+Train\\s+", 0.1082094, tol = 0.008)
  expect_manual_row_approx(sp, "^\\s*11\\.\\s+3\\s+Bus\\s+", 0.1671392, tol = 0.008)
  expect_manual_row_approx(sp, "^\\s*12\\.\\s+3\\s+Car\\s+", 0.5147675, tol = 0.01)

  scor <- manual_section(res, "CORR", "COV")
  expect_manual_row_approx(scor, "^\\s*Bus\\s+", c(0.8909, 1.0000), tol = 0.03)
  expect_manual_row_approx(scor, "^\\s*Car\\s+", c(0.7895, 0.8953, 1.0000), tol = 0.03)

  scov <- manual_section(res, "COV")
  expect_manual_row_approx(scov, "^\\s*Train\\s+", 2, tol = 1e-4)
  expect_manual_row_approx(scov, "^\\s*Bus\\s+", c(1.601736, 1.616288), tol = 0.08)
  expect_manual_row_approx(scov, "^\\s*Car\\s+", c(1.374374, 1.401054, 1.515069), tol = 0.08)
})
