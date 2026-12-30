# Manual entry: https://www.stata.com/manuals/mimiimputechained.pdf
# Worked examples from [MI] mi impute chained (Stata 19)

test_that("mi impute chained: arbitrary missingness, dryrun, by(), savetrace() on mheart8s0", {
  # Example 1: First use on mheart8s0
  res1 <- run_manual_example(c(
    "use mheart8s0, clear",
    "mi impute chained (regress) bmi age = attack smokes hsgrad female, add(10) rseed(1234)",
    "display \"M=\" r(M)",
    "display \"BURNIN=\" r(burnin)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "save out_ch1.dta, replace"
  ), data = "mheart8s0")

  expect_equal(res1$status, 0L, info = res1$output)
  expect_manual_output_match(res1, "Chained equations")
  expect_manual_row_approx(res1, "^\\s*bmi\\s*\\|", c(126, 28, 28, 154), tol = 0)
  expect_manual_row_approx(res1, "^\\s*age\\s*\\|", c(142, 12, 12, 154), tol = 0)
  expect_manual_num_approx(res1, "M", 10, tol = 0)
  expect_manual_num_approx(res1, "BURNIN", 10, tol = 0)
  expect_equal(manual_tag(res1, "METHOD"), "chained")

  d1 <- read_dta(file.path(res1$workdir, "out_ch1.dta"))
  m1 <- d1[d1$`_mi_m` > 0, ]
  expect_true(all(is.finite(m1$bmi) & is.finite(m1$age)))

  # Example 7: by(female), dryrun, omit(), pmm knn(3)
  res2 <- run_manual_example(c(
    "use mheart8s0, clear",
    "mi impute chained (pmm, knn(3) omit(hsgrad)) bmi (regress) age = attack smokes hsgrad, by(female) dryrun",
    "mi impute chained (pmm, knn(3) omit(hsgrad)) bmi (regress) age = attack smokes hsgrad, add(5) by(female, noreport) dots rseed(4321)",
    "display \"NG=\" r(N_g)"
  ), data = "mheart8s0")

  expect_equal(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "Performing setup for each by\\(\\) group:")
  expect_manual_num_approx(res2, "NG", 2, tol = 0)
  expect_manual_row_approx(res2, "^\\s*bmi\\s*\\|", c(95, 21, 21, 116), tol = 0)
  expect_manual_row_approx(res2, "^\\s*age\\s*\\|", c(106, 10, 10, 116), tol = 0)
  expect_manual_row_approx(res2, "^\\s*bmi\\s*\\|", c(31, 7, 7, 38), tol = 0)
  expect_manual_row_approx(res2, "^\\s*age\\s*\\|", c(36, 2, 2, 38), tol = 0)

  # savetrace() and chainonly
  res3 <- run_manual_example(c(
    "use mheart8s0, clear",
    "mi impute chained (regress) bmi age = attack smokes hsgrad female, chainonly burnin(5) savetrace(tr, replace detail) rseed(999)",
    "use tr, clear",
    "display \"TRN=\" _N"
  ), data = "mheart8s0")

  expect_equal(res3$status, 0L, info = res3$output)
  expect_true(file.exists(file.path(res3$workdir, "tr.dta")))
  tr <- read_dta(file.path(res3$workdir, "tr.dta"))
  expected_cols <- c(
    "iter", "m",
    "bmi_mean", "bmi_sd", "bmi_min", "bmi_p25", "bmi_p50", "bmi_p75", "bmi_max",
    "age_mean", "age_sd", "age_min", "age_p25", "age_p50", "age_p75", "age_max"
  )
  expect_true(all(expected_cols %in% names(tr)))
  expect_equal(nrow(tr), 5L) # 1 chain * 5 burnin, wide across ivars
  expect_true(all(tr$m == 0))
})
