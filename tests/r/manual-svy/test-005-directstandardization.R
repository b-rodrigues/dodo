# Stata 19 Survey Data Reference Manual — Direct standardization
# https://www.stata.com/manuals/svydirectstandardization.pdf
#
# Example 1: Crude and age-standardized death rates for Bethnal Green and
# St. George's Hanover Square (stdize.dta), plus mean/proportion & R oracle.

test_that("directstandardization manual 005: example 1 crude and standardized ratios on stdize", {
  res <- run_manual_example(
    c(
      'use "stdize.dta", clear',
      "list, noobs sep(0) sum",
      "generate fpc = 1",
      "svyset, fpc(fpc)",
      'display "CRUDE"',
      "svy: ratio (Bethnal: bgdeaths/bgliving) (Hanover: hsdeaths/hsliving)",
      'display "STD"',
      "svy: ratio (Bethnal: bgdeaths/bgliving) (Hanover: hsdeaths/hsliving), stdize(age) stdweight(bgliving)",
      'display "STD_NSTD=" e(N_stdstrata)'
    ),
    data = "stdize"
  )
  expect_identical(res$status, 0L, info = res$output)

  cr <- manual_section(res, "CRUDE", "STD")
  expect_manual_row_approx(cr, "^\\s*Bethnal\\s+", c(0.0238095, 0), tol = 1e-6)
  expect_manual_row_approx(cr, "^\\s*Hanover\\s+", c(0.0213384, 0), tol = 1e-6)
  expect_manual_output_match(cr, "100% sampling rate")

  st <- manual_section(res, "STD")
  expect_manual_output_match(st, "N\\. of std strata\\s+=\\s+21")
  expect_manual_row_approx(st, "^\\s*Bethnal\\s+", c(0.0238095, 0), tol = 1e-6)
  expect_manual_row_approx(st, "^\\s*Hanover\\s+", c(0.0266409, 0), tol = 1e-6)
  expect_manual_output_match(st, "100% sampling rate")
})

test_that("directstandardization manual 005: R oracle for stdize ratios and nonzero-SE mean", {
  ds <- load_svy_dta("stdize")
  bg_crude <- sum(ds$bgdeaths) / sum(ds$bgliving)
  hs_crude <- sum(ds$hsdeaths) / sum(ds$hsliving)
  pi_bg <- ds$bgliving / sum(ds$bgliving)
  hs_std <- sum(pi_bg * (ds$hsdeaths / ds$hsliving))

  res <- run_manual_example(
    c(
      'use "stdize.dta", clear',
      "generate fpc = 1",
      "svyset, fpc(fpc)",
      "svy: ratio (Bethnal: bgdeaths/bgliving) (Hanover: hsdeaths/hsliving)",
      'display "C_BG=" %16.12g _b[Bethnal]',
      'display "C_HS=" %16.12g _b[Hanover]',
      "svy: ratio (Bethnal: bgdeaths/bgliving) (Hanover: hsdeaths/hsliving), stdize(age) stdweight(bgliving)",
      'display "S_BG=" %16.12g _b[Bethnal]',
      'display "S_HS=" %16.12g _b[Hanover]'
    ),
    data = "stdize"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "C_BG", bg_crude, tol = 1e-8)
  expect_manual_num_approx(res, "C_HS", hs_crude, tol = 1e-8)
  expect_manual_num_approx(res, "S_BG", bg_crude, tol = 1e-8)
  expect_manual_num_approx(res, "S_HS", hs_std, tol = 1e-8)

  # Direct standardization on svy: mean with nonzero SE (nhanes2b)
  db <- load_svy_dta("nhanes2b")
  ok <- !is.na(db$bpsystol) & !is.na(db$race)
  db_ok <- db[ok, ]
  # Verify against Stata formula: R_D = sum_g pi_g * mean_g, z_j = pi_g * (y_j - mean_g) / M_hat_g
  std_w <- c("1" = 0.7, "2" = 0.2, "3" = 0.1)
  db_ok$stdw <- std_w[as.character(db_ok$race)]
  M_g <- tapply(db_ok$finalwgt, db_ok$race, sum)
  mu_g <- tapply(db_ok$finalwgt * db_ok$bpsystol, db_ok$race, sum) / M_g
  est_r <- sum(std_w[names(mu_g)] * mu_g)
  g_str <- as.character(db_ok$race)
  z <- std_w[g_str] * (db_ok$bpsystol - mu_g[g_str]) / M_g[g_str]
  key <- paste(db_ok$stratid, db_ok$psuid, sep = "_")
  psu_z <- rowsum(db_ok$finalwgt * z, key)[, 1]
  psu_s <- tapply(db_ok$stratid, key, function(x) x[1])
  var_r <- sum(sapply(split(psu_z, psu_s), function(v) {
    nh <- length(v)
    if (nh < 2) return(0)
    (nh / (nh - 1)) * sum((v - mean(v))^2)
  }))

  res2 <- run_manual_example(
    c(
      'use "nhanes2b.dta", clear',
      "generate double stdw = cond(race==1, 0.7, cond(race==2, 0.2, 0.1))",
      "svy: mean bpsystol, stdize(race) stdweight(stdw)",
      'display "M_STD=" %16.10g _b[bpsystol]',
      'display "SE_STD=" %16.10g _se[bpsystol]'
    ),
    data = "nhanes2b"
  )
  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_num_approx(res2, "M_STD", est_r, tol = 1e-5)
  expect_manual_num_approx(res2, "SE_STD", sqrt(var_r), tol = 1e-5)
})
