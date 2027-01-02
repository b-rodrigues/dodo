# Manual entry: https://www.stata.com/manuals/mimiimputemlogit.pdf
# Worked example from [MI] mi impute mlogit (Stata 19)

test_that("mi impute mlogit: marstatus on mheart3", {
  res <- run_manual_example(c(
    "use mheart3, clear",
    "mi set mlong",
    "mi register imputed marstatus",
    "mi impute mlogit marstatus attack smokes age bmi female hsgrad, add(10) rseed(555)",
    "display \"M=\" r(M)",
    "display \"METHOD=\" r(method)",
    "display \"IVARS=\" r(ivars)",
    "save out_mlogit.dta, replace"
  ), data = "mheart3")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Multinomial logistic regression")
  expect_manual_row_approx(res, "^\\s*marstatus\\s*\\|", c(147, 7, 7, 154), tol = 0)
  expect_manual_num_approx(res, "M", 10, tol = 0)
  expect_equal(manual_tag(res, "METHOD"), "mlogit")
  expect_equal(manual_tag(res, "IVARS"), "marstatus")

  d <- read_dta(file.path(res$workdir, "out_mlogit.dta"))
  obs_cats <- sort(unique(as.numeric(d$marstatus[d$`_mi_m` == 0 & !is.na(d$marstatus)])))
  imp <- as.numeric(d$marstatus[d$`_mi_m` > 0])
  expect_true(all(imp %in% obs_cats))
})
