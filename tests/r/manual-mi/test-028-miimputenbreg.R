# Manual entry: https://www.stata.com/manuals/mimiimputenbreg.pdf
# Worked example from [MI] mi impute nbreg (Stata 19)

test_that("mi impute nbreg: conditional(if female==1) and dispersion(constant) on mheartpois", {
  res <- run_manual_example(c(
    "use mheartpois, clear",
    "mi set mlong",
    "mi register imputed npreg",
    "mi impute nbreg npreg attack smokes age bmi hsgrad, add(20) conditional(if female==1) rseed(777)",
    "display \"M=\" r(M)",
    "display \"METHOD=\" r(method)",
    "save out_nb.dta, replace",
    "mi impute nbreg npreg attack smokes age bmi hsgrad, replace conditional(if female==1) dispersion(constant) rseed(888)",
    "display \"UPD=\" r(M_update)",
    "save out_nb1.dta, replace"
  ), data = "mheartpois")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Negative binomial regression")
  expect_manual_output_match(res, "Dispersion: mean")
  expect_manual_output_match(res, "Dispersion: constant")
  expect_manual_output_match(res, "npreg: incomplete out-of-sample obs replaced with value 0")
  expect_manual_row_approx(res, "^\\s*npreg\\s*\\|", c(144, 10, 10, 154), tol = 0)
  expect_manual_num_approx(res, "M", 20, tol = 0)
  expect_manual_num_approx(res, "UPD", 20, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "nbreg")

  for (fn in c("out_nb.dta", "out_nb1.dta")) {
    d <- read_dta(file.path(res$workdir, fn))
    imp <- d[d$`_mi_m` > 0, ]
    expect_true(all(is.finite(imp$npreg) & imp$npreg >= 0 & imp$npreg == round(imp$npreg)))
    expect_true(all(imp$npreg[imp$female == 0] == 0))
  }
})
