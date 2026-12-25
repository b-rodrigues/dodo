# Stata 19 Base Reference Manual — demandsys postestimation
# https://www.stata.com/manuals/rdemandsyspostestimation.pdf
#
# Example 1 fits a QUAIDS demand system with demographic variables and then
# reports average expenditure elasticities for households with two children:
#   quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc,
#       prices(p_dairy p_proteins p_fruitveg p_flours p_misc)
#       expenditures(expfd) demographics(n_kids n_adults)
#       labels(Dairy Meats FruitVeg Flours Misc)
#   estat elasticities if n_kids == 2, expenditure

test_that("demandsys postestimation: manual example 1 average expenditure elasticities", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "quietly demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditures(expfd) demographics(n_kids n_adults) labels(Dairy Meats FruitVeg Flours Misc)",
      "estat elasticities if n_kids == 2, expenditure"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Expenditure elasticities\\s+Number of obs\\s*=\\s*751")
  expect_manual_output_match(res, "Dairy\\s+\\.9028921\\s+\\.0240869\\s+37\\.48\\s+0\\.000\\s+\\.8556826\\s+\\.9501016")
  expect_manual_output_match(res, "Meats\\s+1\\.087763\\s+\\.0156852\\s+69\\.35\\s+0\\.000\\s+1\\.05702\\s+1\\.118505")
  expect_manual_output_match(res, "FruitVeg\\s+\\.9978958\\s+\\.0215996\\s+46\\.20\\s+0\\.000\\s+\\.9555614\\s+1\\.04023")
  expect_manual_output_match(res, "Flours\\s+\\.8523383\\s+\\.0220511\\s+38\\.65\\s+0\\.000\\s+\\.8091189\\s+\\.8955576")
  expect_manual_output_match(res, "Misc\\s+\\.9971274\\s+\\.0265993\\s+37\\.49\\s+0\\.000\\s+\\.9449938\\s+1\\.049261")
})

test_that("demandsys postestimation: R oracle validates the two-child sample and manual elasticities", {
  d <- haven::read_dta(manual_data_path("food_consumption"))
  shares <- as.matrix(as.data.frame(d[, c(
    "w_dairy", "w_proteins", "w_fruitveg", "w_flours", "w_misc"
  )]))
  idx <- as.integer(d$n_kids) == 2
  expect_equal(sum(idx), 751)
  expect_true(all(abs(rowSums(shares) - 1) < 1e-6))

  manual_shares <- colMeans(shares[idx, ])
  manual_elasticities <- c(0.9028921, 1.087763, 0.9978958, 0.8523383, 0.9971274)
  # The expenditure-share-weighted average elasticity must equal one.
  expect_equal(sum(manual_shares * manual_elasticities), 1, tolerance = 5e-3)
  expect_equal(dim(d), c(4160, 13))
  expect_true(all(c("n_kids", "n_adults") %in% names(d)))
})
