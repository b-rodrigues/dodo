# Stata 19 Base Reference Manual — zip
# https://www.stata.com/manuals/rzip.pdf

test_that("zip Ex 1: fitting a ZIP model", {
  res <- run_manual_example(
    c(
      'use "fish.dta"',
      "zip count persons livebait, inflate(child camper)"
    ),
    data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Zero-inflated\\s+Poisson\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+250")
  expect_manual_output_match(res, "Inflation\\s+model:\\s+logit\\s+Nonzero\\s+obs\\s+=\\s+108")
  expect_manual_output_match(res, "Zero\\s+obs\\s+=\\s+142")
  expect_manual_output_match(res, "LR\\s+chi2\\(2\\)\\s+=\\s+506\\.48")
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-850\\.7014\\s+Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "persons\\s+\\.8068853\\s+\\.0453288\\s+17\\.80\\s+0\\.000\\s+\\.7180424\\s+\\.8957281")
  expect_manual_output_match(res, "livebait\\s+1\\.757289\\s+\\.2446082\\s+7\\.18\\s+0\\.000\\s+1\\.277866\\s+2\\.236713")
  expect_manual_output_match(res, "_cons\\s+-2\\.178472\\s+\\.2860289\\s+-7\\.62\\s+0\\.000\\s+-2\\.739078\\s+-1\\.617865")
  expect_manual_output_match(res, "inflate")
  expect_manual_output_match(res, "child\\s+1\\.602571\\s+\\.2797719\\s+5\\.73\\s+0\\.000\\s+1\\.054228\\s+2\\.150913")
  # Approx (1e-6): 1-ulp last-digit CI rounding vs Stata 19 PDF.
  expect_manual_row_approx(res, "^\\s*camper\\s+", c(-1.015698, 0.365259, -2.78, 0.005, -1.731593, -0.2998038), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.4922872, 0.3114562, -1.58, 0.114, -1.10273, 0.1181558), tol = 1e-6)
})

test_that("zip Ex 2: comparing model fit with estimates stats", {
  res <- run_manual_example(
    c(
      'use "fish.dta"',
      "zip count persons livebait, inflate(child camper)",
      "estimates store zip",
      "poisson count persons livebait",
      "estimates store pois",
      "estimates stats pois zip"
    ),
    data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Akaike.s\\s+information\\s+criterion\\s+and\\s+Bayesian\\s+information\\s+criterion")
  expect_manual_output_match(res, "Model\\s+N\\s+ll\\(null\\)\\s+ll\\(model\\)\\s+df\\s+AIC\\s+BIC")
  expect_manual_output_match(res, "pois\\s+250\\s+-1647\\.716\\s+-1312\\.178\\s+3\\s+2630\\.356\\s+2640\\.92")
  expect_manual_output_match(res, "zip\\s+250\\s+-1103\\.942\\s+-850\\.7014\\s+6\\s+1713\\.403\\s+1734\\.532")
})
