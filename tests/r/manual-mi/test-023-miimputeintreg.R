# Manual entry: https://www.stata.com/manuals/mimiimputeintreg.pdf
# Worked examples from [MI] mi impute intreg (Stata 19)

test_that("mi impute intreg: Examples 1 and 2 on mheartintreg", {
  res1 <- run_manual_example(c(
    "use mheartintreg, clear",
    "mi set mlong",
    "mi impute intreg newbmi attack smokes age hsgrad female, add(20) ll(lbmi) ul(ubmi) rseed(111)",
    "display \"M=\" r(M)",
    "display \"NMISS=\" r(N_miss)",
    "display \"NCENS=\" r(N_cens)",
    "display \"NLCENS=\" r(N_lcens)",
    "display \"NRCENS=\" r(N_rcens)",
    "display \"NINT=\" r(N_intcens)",
    "display \"METHOD=\" r(method)",
    "display \"LLN=\" r(llname)",
    "display \"ULN=\" r(ulname)",
    "mi describe, detail",
    "save out_intreg1.dta, replace"
  ), data = "mheartintreg")

  expect_equal(res1$status, 0L, info = res1$output)
  expect_manual_output_match(res1, "Interval regression")
  expect_manual_row_approx(res1, "^\\s*newbmi\\s*\\|", c(129, 25, 25, 154), tol = 0)
  expect_manual_num_approx(res1, "M", 20, tol = 0)
  expect_manual_num_approx(res1, "NMISS", 22, tol = 0)
  expect_manual_num_approx(res1, "NCENS", 3, tol = 0)
  expect_manual_num_approx(res1, "NLCENS", 1, tol = 0)
  expect_manual_num_approx(res1, "NRCENS", 1, tol = 0)
  expect_manual_num_approx(res1, "NINT", 1, tol = 0)
  expect_equal(manual_tag(res1, "METHOD"), "intreg")
  expect_equal(manual_tag(res1, "LLN"), "lbmi")
  expect_equal(manual_tag(res1, "ULN"), "ubmi")
  expect_manual_output_match(res1, "newbmi\\(25; 20\\*0\\)")
  expect_manual_output_match(res1, "lbmi\\(23; 20\\*1\\)")
  expect_manual_output_match(res1, "ubmi\\(23; 20\\*1\\)")

  # Example 2: bounded missing values [17, 39]
  res2 <- run_manual_example(c(
    "use mheartintreg, clear",
    "replace lbmi = 17 if lbmi==.",
    "replace ubmi = 39 if ubmi==.",
    "mi set mlong",
    "mi impute intreg newbmi attack smokes age hsgrad female, add(20) ll(lbmi) ul(ubmi) rseed(222)",
    "display \"NMISS2=\" r(N_miss)",
    "display \"NCENS2=\" r(N_cens)",
    "display \"NINT2=\" r(N_intcens)",
    "save out_intreg2.dta, replace"
  ), data = "mheartintreg")

  expect_equal(res2$status, 0L, info = res2$output)
  expect_manual_num_approx(res2, "NMISS2", 0, tol = 0)
  expect_manual_num_approx(res2, "NCENS2", 25, tol = 0)
  expect_manual_num_approx(res2, "NINT2", 25, tol = 0)
  d2 <- read_dta(file.path(res2$workdir, "out_intreg2.dta"))
  imp2 <- d2[d2$`_mi_m` > 0, ]
  expect_true(all(is.finite(imp2$newbmi)))
  expect_true(all(imp2$newbmi >= imp2$lbmi - 1e-6 & imp2$newbmi <= imp2$ubmi + 1e-6))
})
