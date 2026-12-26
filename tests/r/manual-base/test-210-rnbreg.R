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
  expect_manual_output_match(res, "_cons\\s+-2\\.086731\\s+\\.511856\\s+-4\\.08\\s+0\\.000\\s+-3\\.08995\\s+-1\\.083511")
})

test_that("nbreg: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("rod93")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 21L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

