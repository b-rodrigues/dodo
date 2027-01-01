# Manual entry: https://www.stata.com/manuals/mimiimputeologit.pdf
# Worked example from [MI] mi impute ologit (Stata 19)

test_that("mi impute ologit: alcohol on mheart4", {
  res <- run_manual_example(c(
    "use mheart4, clear",
    "mi set mlong",
    "mi register imputed alcohol",
    "mi impute ologit alcohol attack smokes age bmi female hsgrad, add(10) rseed(444)",
    "display \"M=\" r(M)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "save out_ologit.dta, replace"
  ), data = "mheart4")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ordered logistic regression")
  expect_manual_row_approx(res, "^\\s*alcohol\\s*\\|", c(145, 9, 9, 154), tol = 0)
  expect_manual_num_approx(res, "M", 10, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "ologit")
  expect_equal(manual_tag(res, "IVARS"), "alcohol")

  d <- read_dta(file.path(res$workdir, "out_ologit.dta"))
  obs_cats <- sort(unique(as.numeric(d$alcohol[d$`_mi_m` == 0 & !is.na(d$alcohol)])))
  imp <- as.numeric(d$alcohol[d$`_mi_m` > 0])
  expect_true(all(imp %in% obs_cats))
})
