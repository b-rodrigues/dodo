# Manual entry: https://www.stata.com/manuals/mimiimputemonotone.pdf
# Worked examples from [MI] mi impute monotone (Stata 19)

test_that("mi impute monotone: default, custom, dryrun, and non-monotone error", {
  # Default syntax on mheart5s0
  res1 <- run_manual_example(c(
    "use mheart5s0, clear",
    "mi impute monotone (regress) bmi age = attack smokes hsgrad female, add(10) rseed(42)",
    "display \"M=\" r(M)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "display \"UVM=\" r(uvmethods)",
    "save out_mono1.dta, replace"
  ), data = "mheart5s0")

  expect_equal(res1$status, 0L, info = res1$output)
  expect_manual_output_match(res1, "Multivariate imputation")
  expect_manual_output_match(res1, "Monotone method")
  expect_manual_row_approx(res1, "^\\s*bmi\\s*\\|", c(126, 28, 28, 154), tol = 0)
  expect_manual_row_approx(res1, "^\\s*age\\s*\\|", c(142, 12, 12, 154), tol = 0)
  expect_manual_num_approx(res1, "M", 10, tol = 0)
  expect_equal(manual_tag(res1, "METHOD"), "monotone")
  # Most observed (age) imputed before least observed (bmi)
  expect_equal(manual_tag(res1, "IVARS"), "age bmi")

  d1 <- read_dta(file.path(res1$workdir, "out_mono1.dta"))
  m1 <- d1[d1$`_mi_m` > 0, ]
  expect_true(all(is.finite(m1$age) & is.finite(m1$bmi)))

  # Dryrun and custom syntax on mheart6s0
  res2 <- run_manual_example(c(
    "use mheart6s0, clear",
    "mi impute monotone (reg) age bmi (logit if smokes) hightar = attack smokes hsgrad female, dryrun",
    "mi impute monotone (logit hightar attack hsgrad female if smokes) (regress bmi hightar attack smokes hsgrad female) (regress age bmi hightar attack smokes hsgrad female), custom add(5) rseed(99)"
  ), data = "mheart6s0")

  expect_equal(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "Conditional models:")
  expect_manual_output_match(res2, "hightar: logit hightar")
  expect_manual_row_approx(res2, "^\\s*hightar\\s*\\|", c(56, 8, 8, 64), tol = 0)
  expect_manual_row_approx(res2, "^\\s*bmi\\s*\\|", c(130, 24, 24, 154), tol = 0)
  expect_manual_row_approx(res2, "^\\s*age\\s*\\|", c(124, 30, 30, 154), tol = 0)

  # Non-monotone pattern on mheart8s0 must error with rc 459
  res3 <- run_manual_example(c(
    "use mheart8s0, clear",
    "capture noisily mi impute monotone (regress) bmi age = attack smokes hsgrad female, add(5)",
    "display \"RC=\" _rc"
  ), data = "mheart8s0")

  expect_equal(res3$status, 0L, info = res3$output)
  expect_manual_num_approx(res3, "RC", 459, tol = 0)
})
