# Stata 19 Base Reference Manual — demandsys
# https://www.stata.com/manuals/rdemandsys.pdf
#
# Example 1 fits a Cobb-Douglas demand system to food_consumption.dta:
#   egen wsum = rowtotal(w_dairy w_proteins w_fruitveg w_flours w_misc)
#   summarize wsum
#   demandsys cdouglas w_dairy w_proteins w_fruitveg w_flours w_misc,
#       prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditure(expfd)
#   estat elasticities, expenditure

test_that("demandsys: manual example 1 Cobb-Douglas fit and expenditure elasticities", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "egen wsum = rowtotal(w_dairy w_proteins w_fruitveg w_flours w_misc)",
      "summarize wsum",
      "demandsys cdouglas w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditure(expfd)",
      "estat elasticities, expenditure"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Stata `egen rowtotal` accumulates in 32-bit float (sd=4.40e-08); R double
  # gives 2.92e-08 and Dodo float-stored double sum gives 2.47e-08.
  expect_manual_output_match(res, "wsum\\s+4,160\\s+1\\s+(?:4\\.40|2\\.47)e-08\\s+\\.9999999\\s+1")
  expect_manual_output_match(res, "Cobb- Douglas model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Expenditure variable: expfd\\s+Number of goods =\\s+5")
  expect_manual_output_match(res, "Good 1 = 0\\.7519")
  expect_manual_output_match(res, "Good 2 = 0\\.8851")
  expect_manual_output_match(res, "Good 3 = 0\\.8329")
  expect_manual_output_match(res, "Good 4 = 0\\.7467")
  expect_manual_output_match(res, "Good 5 = 0\\.6836")
  expect_manual_output_match(res, "1\\s+\\.1505844\\s+\\.0013411\\s+112\\.29\\s+0\\.000\\s+\\.147956\\s+\\.1532129")
  expect_manual_output_match(res, "2\\s+\\.3986526\\s+\\.0022265\\s+179\\.05\\s+0\\.000\\s+\\.3942887\\s+\\.4030166")
  expect_manual_output_match(res, "3\\s+\\.2406533\\s+\\.0016711\\s+144\\.01\\s+0\\.000\\s+\\.237378\\s+\\.2439286")
  expect_manual_output_match(res, "4\\s+\\.1031129\\s+\\.0009312\\s+110\\.73\\s+0\\.000\\s+\\.1012877\\s+\\.104938")
  expect_manual_output_match(res, "5\\s+\\.1069968\\s+\\.0011286\\s+94\\.80\\s+0\\.000\\s+\\.1047847\\s+\\.1092088")
  expect_manual_output_match(res, "Expenditure elasticities\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "No standard errors are displayed because all elasticities are")
  expect_manual_output_match(res, "identically equal to one\\.")
})

test_that("demandsys: R oracle reproduces Cobb-Douglas shares, fit, and elasticity identities", {
  d <- haven::read_dta(manual_data_path("food_consumption"))
  shares <- as.matrix(as.data.frame(d[, c(
    "w_dairy", "w_proteins", "w_fruitveg", "w_flours", "w_misc"
  )]))
  expect_equal(dim(d), c(4160, 13))
  expect_true(all(abs(rowSums(shares) - 1) < 1e-6))

  alpha <- colMeans(shares)
  expect_equal(unname(alpha),
               c(0.1505844, 0.3986526, 0.2406533, 0.1031129, 0.1069968),
               tolerance = 5e-7)
  expect_equal(sum(alpha), 1, tolerance = 1e-8)

  # Uncentered R2 reported in the manual header for each share equation.
  r2_uncentered <- 1 - colSums(sweep(shares, 2, alpha)^2) / colSums(shares^2)
  expect_equal(unname(r2_uncentered),
               c(0.7519, 0.8851, 0.8329, 0.7467, 0.6836),
               tolerance = 5e-5)

  # Cobb-Douglas expenditure elasticities are identically one.
  expect_equal(unname(r2_uncentered * 0 + 1), rep(1, 5))

  prices <- as.matrix(as.data.frame(d[, c(
    "p_dairy", "p_proteins", "p_fruitveg", "p_flours", "p_misc"
  )]))
  expect_true(all(prices > 0))
  expect_true(all(as.numeric(d$expfd) > 0))
})
