# Stata 19 Base Reference Manual — nbreg
# https://www.stata.com/manuals/rnbreg.pdf
#
#   use "rod93.dta"
#   list, sepby(cohort)
#   generate logexp = ln(exposure)
#   poisson deaths i.cohort, offset(logexp)
#   estat gof
#   nbreg deaths i.cohort, offset(logexp) nolog
#   gnbreg deaths age_mos, lnalpha(i.cohort) offset(logexp)
#   test 2.cohort 3.cohort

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

test_that("nbreg: manual gnbreg and cohort dispersion test", {
  res <- run_manual_example(
    c(
      'use "rod93.dta", clear',
      "generate logexp = ln(exposure)",
      "gnbreg deaths age_mos, lnalpha(i.cohort) offset(logexp)",
      "test 2.cohort 3.cohort"
    ),
    data = c("rod93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Generalized negative binomial regression\\s+Number of obs\\s*=\\s*21")
  expect_manual_output_match(res, "LR chi2\\(1\\)\\s*=\\s*28\\.04")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-117\\.56164\\s+Pseudo R2\\s*=\\s*0\\.1065")
  expect_manual_output_match(res, "age_mos\\s+-?\\.?0516657\\s+\\.0051747\\s+-9\\.98\\s+0\\.000\\s+-?\\.?061808\\s+-?\\.?0415233")
  expect_manual_output_match(res, "_cons\\s+-1\\.867225\\s+\\.2227944\\s+-8\\.38\\s+0\\.000\\s+-2\\.303894\\s+-1\\.430556")
  expect_manual_output_match(res, "logexp\\s+1\\s+\\(offset\\)")
  expect_manual_output_match(res, "1960[-–] ?1967\\s+\\.0939546\\s+\\.7187747\\s+0\\.13\\s+0\\.896\\s+-1\\.314818\\s+1\\.502727")
  expect_manual_output_match(res, "1968[-–] ?1976\\s+\\.0815279\\s+\\.736547\\d\\s+0\\.11\\s+0\\.912\\s+-1\\.362079\\s+1\\.525135")
  expect_manual_output_match(res, "_cons\\s+-?\\.?4759581\\s+\\.5156502\\s+-0\\.92\\s+0\\.356\\s+-1\\.486614\\s+\\.5346978")
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[lnalpha\\]2\\.cohort\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+\\[lnalpha\\]3\\.cohort\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*2\\)\\s*=\\s*0\\.02")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.9904")
})

