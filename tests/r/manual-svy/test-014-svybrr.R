# Stata 19 Survey Data Reference Manual — svy brr
# https://www.stata.com/manuals/svysvybrr.pdf
#
# Examples 1-2: BRR replicate weights on nhanes2brr (standard & mse),
# Hadamard matrix BRR on nhanes2, standalone brr alias, plus R oracles.

test_that("svybrr manual 014: examples 1-2 on nhanes2brr and nhanes2", {
  res <- run_manual_example(
    c(
      'display "EX1_DESC"',
      'use "nhanes2.dta", clear',
      "svydescribe",
      'display "EX1_SVY"',
      'use "nhanes2brr.dta", clear',
      "svyset",
      'display "EX1_BRR"',
      "svy brr WtoH = (_b[weight]/_b[height]), nodots: total weight height",
      'display "EX1_REPS=" e(N_reps)',
      'display "EX1_DF=" e(df_r)',
      'display "EX1_VCE=" e(vce)',
      'display "EX1_MSE"',
      "svy brr WtoH = (_b[weight]/_b[height]), mse nodots: total weight height",
      'display "EX2"',
      'use "nhanes2.dta", clear',
      "matrix h2 = (-1, 1 \\ 1, 1)",
      "matrix h32 = h2",
      "forvalues i = 1/4 {",
      "  matrix h32 = h2 # h32",
      "}",
      "svy brr, hadamard(h32) nodots: ratio (WtoH: weight/height)",
      'display "EX2_B=" %16.10g _b[WtoH]',
      'display "EX2_SE=" %16.10g _se[WtoH]'
    ),
    data = c("nhanes2", "nhanes2brr")
  )
  expect_identical(res$status, 0L, info = res$output)

  e1d <- manual_section(res, "EX1_DESC", "EX1_SVY")
  expect_manual_row_approx(e1d, "^\\s*31\\s+62\\s+", c(10351, 67, 167.0, 288), tol = 0.1)

  e1s <- manual_section(res, "EX1_SVY", "EX1_BRR")
  expect_manual_output_match(e1s, "VCE:\\s+brr")
  expect_manual_output_match(e1s, "BRR weights:\\s+brr_1")

  e1b <- manual_section(res, "EX1_BRR", "EX1_MSE")
  expect_manual_num_approx(e1b, "EX1_REPS", 32, tol = 0)
  expect_manual_num_approx(e1b, "EX1_DF", 31, tol = 0)
  expect_manual_row_approx(e1b, "^\\s*WtoH\\s+", c(0.4268116, 0.0008904, 479.36, 0.000, 0.4249957, 0.4286276), tol = 1e-4)

  e1m <- manual_section(res, "EX1_MSE", "EX2")
  expect_manual_output_match(e1m, "BRR \\*")
  expect_manual_row_approx(e1m, "^\\s*WtoH\\s+", c(0.4268116, 0.0008904, 479.36, 0.000, 0.4249957, 0.4286276), tol = 1e-4)

  e2 <- manual_section(res, "EX2")
  expect_manual_num_approx(e2, "EX2_B", 0.4268116, tol = 1e-5)
  expect_manual_num_approx(e2, "EX2_SE", 0.0008904, tol = 1e-5)
})

test_that("svybrr manual 014: R svrepdesign oracle on nhanes2brr", {
  dbrr <- load_svy_dta("nhanes2brr")
  rep_cols <- grep("^brr_", names(dbrr), value = TRUE)
  des_var <- survey::svrepdesign(
    weights = ~finalwgt, repweights = dbrr[, rep_cols],
    type = "BRR", data = dbrr, mse = FALSE, combined.weights = TRUE
  )
  des_mse <- survey::svrepdesign(
    weights = ~finalwgt, repweights = dbrr[, rep_cols],
    type = "BRR", data = dbrr, mse = TRUE, combined.weights = TRUE
  )
  rv <- survey::svyratio(~weight, ~height, des_var)
  rm <- survey::svyratio(~weight, ~height, des_mse)

  res <- run_manual_example(
    c(
      'use "nhanes2brr.dta", clear',
      "svy brr WtoH = (_b[weight]/_b[height]), nodots: total weight height",
      'display "V_B=" %16.10g _b[WtoH]',
      'display "V_SE=" %16.10g _se[WtoH]',
      "brr WtoH = (_b[weight]/_b[height]), mse nodots: total weight height",
      'display "M_SE=" %16.10g _se[WtoH]'
    ),
    data = "nhanes2brr"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "V_B", as.numeric(coef(rv)), tol = 1e-6)
  expect_manual_num_approx(res, "V_SE", as.numeric(survey::SE(rv)), tol = 1e-6)
  expect_manual_num_approx(res, "M_SE", as.numeric(survey::SE(rm)), tol = 1e-6)
})
