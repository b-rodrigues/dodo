# Stata 19 Base Reference Manual — nbreg
# https://www.stata.com/manuals/rnbreg.pdf
#
#   use "rod93.dta"
#   list, sepby(cohort)
#   generate logexp = ln(exposure)
#   poisson deaths i.cohort, offset(logexp)
#   estat gof
#   nbreg deaths i.cohort, offset(logexp) nolog

test_that("nbreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"rod93.dta\"",
      "list, sepby(cohort)",
      "generate logexp = ln(exposure)",
      "poisson deaths i.cohort, offset(logexp)",
      "estat gof",
      "nbreg deaths i.cohort, offset(logexp) nolog"
    )
    , data = c("rod93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+21")
  expect_manual_output_match(res, "_cons\\s+-3\\.899488\\s+\\.0411345\\s+-94\\.80\\s+0\\.000\\s+-3\\.98011\\s+-3\\.818866")
  expect_manual_output_match(res, "Negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+21")
  # Approx (1e-5): last-digit MLE rounding (-2.08673 vs -2.086731).
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-2.086731, 0.511856, -4.08, 0.000, -3.08995, -1.083511), tol = 1e-5)
})

