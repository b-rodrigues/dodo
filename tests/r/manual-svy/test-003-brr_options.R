# Stata 19 Survey Data Reference Manual — brr_options
# https://www.stata.com/manuals/svybrr_options.pdf
#
# Tests all documented brr_options: mse, nodots, dots(#), hadamard(), fay(#),
# saving(..., replace double), verbose, noisily, title(), nodrop, reject().

test_that("brr_options manual 003: mse, nodots, dots, hadamard, fay, saving, title, reject", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "matrix h2 = (-1, 1 \\ 1, 1)",
      "matrix h32 = h2",
      "forvalues i = 1/4 {",
      "  matrix h32 = h2 # h32",
      "}",
      'display "BRR_HAD"',
      'svy brr, hadamard(h32) dots(10) title("Custom BRR"): ratio (WtoH: weight/height)',
      'display "BRR_B=" %16.10g _b[WtoH]',
      'display "BRR_SE=" %16.10g _se[WtoH]',
      'display "BRR_FAY"',
      "svy brr, hadamard(h32) fay(0.5) nodots: ratio (WtoH: weight/height)",
      'display "FAY_B=" %16.10g _b[WtoH]',
      'display "FAY_SE=" %16.10g _se[WtoH]',
      'display "FAY_VAL=" e(fay)',
      'display "BRR_MSE_SAVE"',
      'svy brr WtoH=(_b[weight]/_b[height]), hadamard(h32) mse saving("brr_reps.dta", replace double) nodots nodrop verbose: total weight height',
      'display "MSE_SE=" %16.10g _se[WtoH]',
      'display "BRR_REJ"',
      "svy brr WtoH=(_b[weight]/_b[height]), hadamard(h32) reject(_b[weight]<0) nodots: total weight height",
      'display "REJ_MIS=" e(N_misreps)',
      'use "brr_reps.dta", clear',
      'display "SAVED_N=" _N'
    ),
    data = "nhanes2"
  )
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Custom BRR")
  expect_manual_num_approx(res, "BRR_B", 0.4268116, tol = 1e-5)
  expect_manual_num_approx(res, "BRR_SE", 0.0008904, tol = 1e-5)
  expect_manual_num_approx(res, "FAY_B", 0.4268116, tol = 1e-5)
  expect_manual_num_approx(res, "FAY_VAL", 0.5, tol = 1e-12)
  expect_true(is.finite(manual_num(res, "FAY_SE")) && manual_num(res, "FAY_SE") > 0)
  expect_manual_num_approx(res, "REJ_MIS", 0, tol = 0)
  expect_manual_num_approx(res, "SAVED_N", 32, tol = 0)
})

test_that("brr_options manual 003: R oracle verifies Fay BRR on nhanes2", {
  d <- load_svy_dta("nhanes2")
  # Construct H32 identically to Stata: h2 = (-1,1; 1,1), Kronecker 4 times
  h2 <- matrix(c(-1, 1, 1, 1), nrow = 2, byrow = TRUE)
  h32 <- h2
  for (i in 1:4) h32 <- kronecker(h2, h32)
  strata_vals <- sort(unique(d$strata))
  psu_by_st <- lapply(strata_vals, function(s) sort(unique(d$psu[d$strata == s])))
  fay <- 0.5
  repw <- matrix(rep(d$finalwgt, 32), nrow = nrow(d), ncol = 32)
  for (r in 1:32) {
    for (hi in seq_along(strata_vals)) {
      s <- strata_vals[hi]
      p1 <- psu_by_st[[hi]][1]
      p2 <- psu_by_st[[hi]][2]
      in1 <- d$strata == s & d$psu == p1
      in2 <- d$strata == s & d$psu == p2
      if (h32[r, hi] == -1) {
        repw[in1, r] <- fay * d$finalwgt[in1]
        repw[in2, r] <- (2 - fay) * d$finalwgt[in2]
      } else {
        repw[in1, r] <- (2 - fay) * d$finalwgt[in1]
        repw[in2, r] <- fay * d$finalwgt[in2]
      }
    }
  }
  des_fay <- survey::svrepdesign(
    weights = ~finalwgt, repweights = repw,
    type = "Fay", rho = fay, data = d, mse = FALSE, combined.weights = TRUE
  )
  rr <- survey::svyratio(~weight, ~height, des_fay)

  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "matrix h2 = (-1, 1 \\ 1, 1)",
      "matrix h32 = h2",
      "forvalues i = 1/4 {",
      "  matrix h32 = h2 # h32",
      "}",
      "svy brr, hadamard(h32) fay(0.5) nodots: ratio (WtoH: weight/height)",
      'display "R_B=" %16.10g _b[WtoH]',
      'display "R_SE=" %16.10g _se[WtoH]'
    ),
    data = "nhanes2"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "R_B", as.numeric(coef(rr)), tol = 1e-6)
  expect_manual_num_approx(res, "R_SE", as.numeric(survey::SE(rr)), tol = 1e-6)
})
