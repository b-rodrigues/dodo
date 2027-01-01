# Manual entry: https://www.stata.com/manuals/mimiimputeregress.pdf
# Worked examples from [MI] mi impute regress (Stata 19)

test_that("mi impute regress: lnbmi transform and passive bmi on mheart0", {
  res <- run_manual_example(c(
    "use mheart0, clear",
    "generate lnbmi = ln(bmi)",
    "mi set mlong",
    "mi register imputed lnbmi",
    "mi impute regress lnbmi attack smokes age hsgrad female, add(20) rseed(2232)",
    "display \"M=\" r(M)",
    "display \"M_add=\" r(M_add)",
    "display \"M_update=\" r(M_update)",
    "display \"k_ivars=\" r(k_ivars)",
    "display \"N_g=\" r(N_g)",
    "display \"method=\" r(method)",
    "display \"ivars=\" r(ivars)",
    "mi register passive bmi",
    "quietly mi passive: replace bmi = exp(lnbmi)",
    "mi describe, detail",
    "save out_reg.dta, replace"
  ), data = "mheart0")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Univariate imputation")
  expect_manual_output_match(res, "Linear regression")
  expect_manual_output_match(res, "Imputed: m=1 through m=20")
  expect_manual_row_approx(res, "^\\s*lnbmi\\s*\\|", c(132, 22, 22, 154), tol = 0)
  expect_manual_num_approx(res, "M", 20, tol = 0)
  expect_manual_num_approx(res, "M_add", 20, tol = 0)
  expect_manual_num_approx(res, "M_update", 0, tol = 0)
  expect_manual_num_approx(res, "k_ivars", 1, tol = 0)
  expect_manual_num_approx(res, "N_g", 1, tol = 0)
  expect_equal(manual_tag(res, "method"), "regress")
  expect_equal(manual_tag(res, "ivars"), "lnbmi")

  d <- read_dta(file.path(res$workdir, "out_reg.dta"))
  m_gt0 <- d[d$`_mi_m` > 0, ]
  expect_true(all(is.finite(m_gt0$lnbmi)))
  expect_true(all(is.finite(m_gt0$bmi) & m_gt0$bmi > 0))
  expect_equal(as.numeric(m_gt0$bmi), exp(as.numeric(m_gt0$lnbmi)), tolerance = 1e-5)
})
