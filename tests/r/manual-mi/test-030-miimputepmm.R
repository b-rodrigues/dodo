# Manual entry: https://www.stata.com/manuals/mimiimputepmm.pdf
# Worked examples from [MI] mi impute pmm (Stata 19)

test_that("mi impute pmm: knn(1) and replace knn(5) on mheart0", {
  res <- run_manual_example(c(
    "use mheart0, clear",
    "mi set mlong",
    "mi register imputed bmi",
    "mi impute pmm bmi attack smokes age hsgrad female, add(20) knn(1) rseed(1234)",
    "display \"M1=\" r(M)",
    "display \"ADD1=\" r(M_add)",
    "display \"KNN1=\" r(knn)",
    "display \"METHOD=\" r(method)",
    "mi impute pmm bmi attack smokes age hsgrad female, replace knn(5) rseed(5678)",
    "display \"M2=\" r(M)",
    "display \"ADD2=\" r(M_add)",
    "display \"UPD2=\" r(M_update)",
    "display \"KNN2=\" r(knn)",
    "save out_pmm.dta, replace"
  ), data = "mheart0")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive mean matching")
  expect_manual_output_match(res, "Nearest neighbors = 1")
  expect_manual_output_match(res, "Nearest neighbors = 5")
  expect_manual_row_approx(res, "^\\s*bmi\\s*\\|", c(132, 22, 22, 154), tol = 0)
  expect_manual_num_approx(res, "M1", 20, tol = 0)
  expect_manual_num_approx(res, "ADD1", 20, tol = 0)
  expect_manual_num_approx(res, "KNN1", 1, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "pmm")
  expect_manual_num_approx(res, "M2", 20, tol = 0)
  expect_manual_num_approx(res, "ADD2", 0, tol = 0)
  expect_manual_num_approx(res, "UPD2", 20, tol = 0)
  expect_manual_num_approx(res, "KNN2", 5, tol = 0)

  d <- read_dta(file.path(res$workdir, "out_pmm.dta"))
  obs_vals <- unique(d$bmi[d$`_mi_m` == 0 & !is.na(d$bmi)])
  imp_vals <- d$bmi[d$`_mi_m` > 0]
  expect_true(all(is.finite(imp_vals)))
  expect_true(all(imp_vals %in% obs_vals))
})
