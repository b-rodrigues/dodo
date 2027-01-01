# Manual entry: https://www.stata.com/manuals/mimiimputetruncreg.pdf
# Worked examples from [MI] mi impute truncreg (Stata 19)

test_that("mi impute truncreg: constant limits ll(17) ul(39) and variable limits on mheart0", {
  res <- run_manual_example(c(
    "use mheart0, clear",
    "mi set mlong",
    "mi register imputed bmi",
    "mi impute truncreg bmi attack smokes age hsgrad female, add(20) ll(17) ul(39) rseed(101)",
    "display \"M1=\" r(M)",
    "display \"NTRUNC1=\" r(N_trunc)",
    "display \"LL1=\" r(ll)",
    "display \"UL1=\" r(ul)",
    "display \"METHOD=\" r(method)",
    "save out_trunc1.dta, replace",
    "quietly mi xeq: generate lbmi = cond(female==1, 14, 17)",
    "quietly mi xeq: generate ubmi = cond(female==1, 55, 50)",
    "mi impute truncreg bmi attack smokes age hsgrad female, replace ll(lbmi) ul(ubmi) rseed(202)",
    "display \"UPD2=\" r(M_update)",
    "display \"NTRUNC2=\" r(N_trunc)",
    "save out_trunc2.dta, replace"
  ), data = "mheart0")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated regression")
  expect_manual_row_approx(res, "^\\s*bmi\\s*\\|", c(132, 22, 22, 154), tol = 0)
  expect_manual_num_approx(res, "M1", 20, tol = 0)
  expect_manual_num_approx(res, "NTRUNC1", 0, tol = 0)
  expect_manual_num_approx(res, "LL1", 17, tol = 0)
  expect_manual_num_approx(res, "UL1", 39, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "truncreg")
  expect_manual_num_approx(res, "UPD2", 20, tol = 0)
  expect_manual_num_approx(res, "NTRUNC2", 0, tol = 0)

  d1 <- read_dta(file.path(res$workdir, "out_trunc1.dta"))
  imp1 <- d1$bmi[d1$`_mi_m` > 0]
  expect_true(all(is.finite(imp1) & imp1 >= 17 & imp1 <= 39))

  d2 <- read_dta(file.path(res$workdir, "out_trunc2.dta"))
  imp2 <- d2[d2$`_mi_m` > 0, ]
  expect_true(all(is.finite(imp2$bmi)))
  expect_true(all(imp2$bmi >= imp2$lbmi & imp2$bmi <= imp2$ubmi))
})
