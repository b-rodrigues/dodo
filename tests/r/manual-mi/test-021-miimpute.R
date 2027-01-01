# Manual entry: https://www.stata.com/manuals/mimiimpute.pdf
# Worked examples from [MI] mi impute (Stata 19)

test_that("mi impute: univariate and multivariate examples on mheart1s0, mheart5s0, mheart7s0", {
  # Univariate regress on mheart1s0
  res1 <- run_manual_example(c(
    "use mheart1s0, clear",
    "mi impute regress bmi attack smokes age hsgrad female, add(10) rseed(2232)",
    "display \"M=\" r(M)",
    "display \"KIV=\" r(k_ivars)",
    "mi describe, detail",
    "save out_imp1.dta, replace"
  ), data = "mheart1s0")

  expect_equal(res1$status, 0L, info = res1$output)
  expect_manual_output_match(res1, "Univariate imputation")
  expect_manual_row_approx(res1, "^\\s*bmi\\s*\\|", c(132, 22, 22, 154), tol = 0)
  expect_manual_num_approx(res1, "M", 10, tol = 0)
  expect_manual_num_approx(res1, "KIV", 1, tol = 0)

  # Multivariate monotone on mheart5s0
  res2 <- run_manual_example(c(
    "use mheart5s0, clear",
    "mi impute monotone (regress) bmi age = attack smokes hsgrad female, add(10) rseed(2232)",
    "display \"M=\" r(M)",
    "display \"KIV=\" r(k_ivars)",
    "display \"METHOD=\" r(method)"
  ), data = "mheart5s0")

  expect_equal(res2$status, 0L, info = res2$output)
  expect_manual_row_approx(res2, "^\\s*age\\s*\\|", c(142, 12, 12, 154), tol = 0)
  expect_manual_row_approx(res2, "^\\s*bmi\\s*\\|", c(126, 28, 28, 154), tol = 0)
  expect_manual_num_approx(res2, "M", 10, tol = 0)
  expect_manual_num_approx(res2, "KIV", 2, tol = 0)
  expect_equal(manual_tag(res2, "METHOD"), "monotone")

  # Subsample / conditional imputation with by() on mheart1s0
  res3 <- run_manual_example(c(
    "use mheart1s0, clear",
    "mi impute regress bmi attack smokes age hsgrad, add(5) by(female) rseed(123)",
    "display \"NG=\" r(N_g)",
    "display \"BY=\" r(by)"
  ), data = "mheart1s0")

  expect_equal(res3$status, 0L, info = res3$output)
  expect_manual_num_approx(res3, "NG", 2, tol = 0)
  expect_equal(manual_tag(res3, "BY"), "female")
})
