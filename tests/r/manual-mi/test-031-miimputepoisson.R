# Manual entry: https://www.stata.com/manuals/mimiimputepoisson.pdf
# Worked example from [MI] mi impute poisson (Stata 19)

test_that("mi impute poisson: conditional(if female==1) on mheartpois", {
  res <- run_manual_example(c(
    "use mheartpois, clear",
    "mi set mlong",
    "mi register imputed npreg",
    "mi impute poisson npreg attack smokes age bmi hsgrad, add(20) conditional(if female==1) rseed(666)",
    "display \"M=\" r(M)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "save out_pois.dta, replace"
  ), data = "mheartpois")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Poisson regression")
  expect_manual_output_match(res, "Conditional imputation:")
  expect_manual_output_match(res, "npreg: incomplete out-of-sample obs replaced with value 0")
  expect_manual_row_approx(res, "^\\s*npreg\\s*\\|", c(144, 10, 10, 154), tol = 0)
  expect_manual_num_approx(res, "M", 20, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "poisson")

  d <- read_dta(file.path(res$workdir, "out_pois.dta"))
  imp <- d[d$`_mi_m` > 0, ]
  expect_true(all(is.finite(imp$npreg) & imp$npreg >= 0 & imp$npreg == round(imp$npreg)))
  # Males had missing npreg replaced with conditional constant 0
  expect_true(all(imp$npreg[imp$female == 0] == 0))
})
