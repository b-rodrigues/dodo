# Manual entry: https://www.stata.com/manuals/mimiimputelogit.pdf
# Worked example from [MI] mi impute logit (Stata 19)

test_that("mi impute logit: hsgrad on mheart2", {
  res <- run_manual_example(c(
    "use mheart2, clear",
    "mi set mlong",
    "mi register imputed hsgrad",
    "mi impute logit hsgrad attack smokes age bmi female, add(10) rseed(333)",
    "display \"M=\" r(M)",
    "display \"PP=\" r(pp)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "save out_logit.dta, replace"
  ), data = "mheart2")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic regression")
  expect_manual_row_approx(res, "^\\s*hsgrad\\s*\\|", c(136, 18, 18, 154), tol = 0)
  expect_manual_num_approx(res, "M", 10, tol = 0)
  expect_manual_num_approx(res, "PP", 0, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "logit")
  expect_equal(manual_tag(res, "IVARS"), "hsgrad")

  d <- read_dta(file.path(res$workdir, "out_logit.dta"))
  imp <- d$hsgrad[d$`_mi_m` > 0]
  expect_true(all(imp %in% c(0, 1)))
})
