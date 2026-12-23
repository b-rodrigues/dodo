# Oracle tests for Track D multilevel & panel extensions:
#   - mepoisson ... || group: (adaptive Gauss-Hermite quadrature MLE)
#   - xtivreg depvar exog (endog = instr), fe (within-panel 2SLS)
# Ground truth: Stata 19 [ME] mepoisson (epilepsy.dta) and [XT] xtivreg (nlswork.dta).

test_that("mepoisson matches Stata 19 manual on epilepsy.dta", {
  epilepsy <- file.path(repo_root(), "references", "data", "epilepsy.dta")
  skip_if_not(file.exists(epilepsy), "epilepsy.dta not fetched locally")

  do_code <- sprintf('
    use "%s", clear
    mepoisson seizures treat lbas lbas_trt lage v4 || subject:
    display "N=" e(N) " NG=" e(N_g) " LL=" e(ll) " CHI2=" e(chi2)
    display "VARU=" e(var_u) " SEVARU=" e(se_var_u)
    display "B_TRT=" _b[treat] " SE_TRT=" _se[treat]
    display "B_LBAS=" _b[lbas] " SE_LBAS=" _se[lbas]
    display "B_LT=" _b[lbas_trt] " SE_LT=" _se[lbas_trt]
    display "B_LAGE=" _b[lage] " SE_LAGE=" _se[lage]
    display "B_V4=" _b[v4] " SE_V4=" _se[v4]
    display "B_C=" _b[_cons] " SE_C=" _se[_cons]
  ', epilepsy)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")

  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=[-0-9.eE+]+"), out))
    as.numeric(sub(paste0(key, "="), "", m))
  }

  # Stata 19 [ME] mepoisson p. 9
  expect_equal(grab("N"), 236)
  expect_equal(grab("NG"), 59)
  expect_equal(grab("LL"), -665.29067, tolerance = 1e-4)
  expect_equal(grab("CHI2"), 121.70, tolerance = 0.05)
  expect_equal(grab("VARU"), 0.2528664, tolerance = 1e-4)
  expect_equal(grab("SEVARU"), 0.0589844, tolerance = 1e-4)
  expect_equal(grab("B_TRT"), -0.9330306, tolerance = 1e-4)
  expect_equal(grab("SE_TRT"), 0.4007512, tolerance = 1e-4)
  expect_equal(grab("B_LBAS"), 0.8844225, tolerance = 1e-4)
  expect_equal(grab("SE_LBAS"), 0.1312033, tolerance = 1e-4)
  expect_equal(grab("B_LT"), 0.3382561, tolerance = 1e-4)
  expect_equal(grab("SE_LT"), 0.2033021, tolerance = 1e-4)
  expect_equal(grab("B_LAGE"), 0.4842226, tolerance = 1e-4)
  expect_equal(grab("SE_LAGE"), 0.3471905, tolerance = 1e-4)
  expect_equal(grab("B_V4"), -0.1610871, tolerance = 1e-5)
  expect_equal(grab("SE_V4"), 0.0545758, tolerance = 1e-5)
  expect_equal(grab("B_C"), 2.154578, tolerance = 1e-4)
  expect_equal(grab("SE_C"), 0.2199928, tolerance = 1e-4)
})

test_that("xtivreg ..., fe matches Stata 19 manual on nlswork.dta", {
  nlswork <- file.path(repo_root(), "references", "data", "nlswork.dta")
  skip_if_not(file.exists(nlswork), "nlswork.dta not fetched locally")

  do_code <- sprintf('
    use "%s", clear
    xtset idcode
    xtivreg ln_wage age c.age#c.age not_smsa (tenure = union south), fe
    display "N=" e(N) " NG=" e(N_g) " SIGU=" e(sigma_u) " SIGE=" e(sigma_e) " RHO=" e(rho)
    display "B_TEN=" _b[tenure] " SE_TEN=" _se[tenure]
    display "B_AGE=" _b[age] " SE_AGE=" _se[age]
    display "B_AGE2=" _b[c.age#c.age] " SE_AGE2=" _se[c.age#c.age]
    display "B_NS=" _b[not_smsa] " SE_NS=" _se[not_smsa]
    display "B_C=" _b[_cons] " SE_C=" _se[_cons]
  ', nlswork)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)
  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")

  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=[-0-9.eE+]+"), out))
    as.numeric(sub(paste0(key, "="), "", m))
  }

  # Stata 19 [XT] xtivreg p. 10
  expect_equal(grab("N"), 19007)
  expect_equal(grab("NG"), 4134)
  expect_equal(grab("SIGU"), 0.70661941, tolerance = 1e-5)
  expect_equal(grab("SIGE"), 0.63029359, tolerance = 1e-5)
  expect_equal(grab("RHO"), 0.55690561, tolerance = 1e-5)
  expect_equal(grab("B_TEN"), 0.2403531, tolerance = 1e-6)
  expect_equal(grab("SE_TEN"), 0.0373419, tolerance = 1e-6)
  expect_equal(grab("B_AGE"), 0.0118437, tolerance = 1e-6)
  expect_equal(grab("SE_AGE"), 0.0090032, tolerance = 1e-6)
  expect_equal(grab("B_AGE2"), -0.0012145, tolerance = 1e-6)
  expect_equal(grab("SE_AGE2"), 0.0001968, tolerance = 1e-6)
  expect_equal(grab("B_NS"), -0.0167178, tolerance = 1e-6)
  expect_equal(grab("SE_NS"), 0.0339236, tolerance = 1e-6)
  expect_equal(grab("B_C"), 1.678287, tolerance = 1e-5)
  expect_equal(grab("SE_C"), 0.1626657, tolerance = 1e-6)
})
