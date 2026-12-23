# Oracle tests for Track C causal inference commands:
#   - teffects ra (ATE, ATET, POmeans)
#   - teffects ipw (ATE, ATET)
#   - teffects aipw (ATE)
#   - didregress / xtdidregress (two-way FE DiD with group-clustered SEs)
# Ground truth: Stata 19 [CAUSAL] manuals on cattaneo2.dta and hospdd.dta.

test_that("teffects ra, ipw, and aipw match Stata 19 manual on cattaneo2.dta", {
  cattaneo <- file.path(repo_root(), "references", "data", "cattaneo2.dta")
  skip_if_not(file.exists(cattaneo), "cattaneo2.dta not fetched locally")

  do_code <- sprintf('
    use "%s", clear

    teffects ra (bweight prenatal1 mmarried mage fbaby) (mbsmoke)
    display "RA_N=" e(N)
    display "RA_ATE=" _b[ATE:r1vs0.mbsmoke] " RA_ATESE=" _se[ATE:r1vs0.mbsmoke]
    display "RA_PO0=" _b[POmean:0.mbsmoke] " RA_PO0SE=" _se[POmean:0.mbsmoke]

    teffects ra (bweight prenatal1 mmarried mage fbaby) (mbsmoke), atet
    display "RAT_ATET=" _b[ATET:r1vs0.mbsmoke] " RAT_SE=" _se[ATET:r1vs0.mbsmoke]
    display "RAT_PO0=" _b[POmean:0.mbsmoke] " RAT_PO0SE=" _se[POmean:0.mbsmoke]

    teffects ipw (bweight) (mbsmoke mmarried c.mage##c.mage fbaby medu, probit)
    display "IPW_ATE=" _b[ATE:r1vs0.mbsmoke] " IPW_SE=" _se[ATE:r1vs0.mbsmoke]
    display "IPW_PO0=" _b[POmean:0.mbsmoke] " IPW_PO0SE=" _se[POmean:0.mbsmoke]

    teffects ipw (bweight) (mbsmoke mmarried c.mage##c.mage fbaby medu, probit), atet
    display "IPWT_ATET=" _b[ATET:r1vs0.mbsmoke] " IPWT_SE=" _se[ATET:r1vs0.mbsmoke]
    display "IPWT_PO0=" _b[POmean:0.mbsmoke] " IPWT_PO0SE=" _se[POmean:0.mbsmoke]

    teffects aipw (bweight prenatal1 mmarried mage fbaby) (mbsmoke mmarried c.mage##c.mage fbaby medu, probit)
    display "AIPW_ATE=" _b[ATE:r1vs0.mbsmoke] " AIPW_SE=" _se[ATE:r1vs0.mbsmoke]
    display "AIPW_PO0=" _b[POmean:0.mbsmoke] " AIPW_PO0SE=" _se[POmean:0.mbsmoke]
  ', cattaneo)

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

  # Stata 19 [CAUSAL] teffects ra p. 5-6
  expect_equal(grab("RA_N"), 4642)
  expect_equal(grab("RA_ATE"), -239.6392, tolerance = 1e-4)
  expect_equal(grab("RA_ATESE"), 23.82402, tolerance = 1e-4)
  expect_equal(grab("RA_PO0"), 3403.242, tolerance = 1e-3)
  expect_equal(grab("RA_PO0SE"), 9.525207, tolerance = 1e-5)

  expect_equal(grab("RAT_ATET"), -223.3017, tolerance = 1e-4)
  expect_equal(grab("RAT_SE"), 22.7422, tolerance = 1e-4)
  expect_equal(grab("RAT_PO0"), 3360.961, tolerance = 1e-3)
  expect_equal(grab("RAT_PO0SE"), 12.75749, tolerance = 1e-4)

  # Stata 19 [CAUSAL] teffects ipw p. 5-6
  expect_equal(grab("IPW_ATE"), -230.6886, tolerance = 1e-4)
  expect_equal(grab("IPW_SE"), 25.81524, tolerance = 1e-4)
  expect_equal(grab("IPW_PO0"), 3403.463, tolerance = 1e-3)
  expect_equal(grab("IPW_PO0SE"), 9.571369, tolerance = 1e-5)

  expect_equal(grab("IPWT_ATET"), -225.1773, tolerance = 1e-4)
  expect_equal(grab("IPWT_SE"), 23.66458, tolerance = 1e-4)
  expect_equal(grab("IPWT_PO0"), 3362.837, tolerance = 1e-3)
  expect_equal(grab("IPWT_PO0SE"), 14.20149, tolerance = 1e-4)

  # Stata 19 [CAUSAL] teffects aipw p. 6
  expect_equal(grab("AIPW_ATE"), -230.9892, tolerance = 1e-4)
  expect_equal(grab("AIPW_SE"), 26.21056, tolerance = 1e-4)
  expect_equal(grab("AIPW_PO0"), 3403.355, tolerance = 1e-3)
  expect_equal(grab("AIPW_PO0SE"), 9.568472, tolerance = 1e-5)
})

test_that("didregress matches Stata 19 manual on hospdd.dta", {
  hospdd <- file.path(repo_root(), "references", "data", "hospdd.dta")
  skip_if_not(file.exists(hospdd), "hospdd.dta not fetched locally")

  do_code <- sprintf('
    use "%s", clear
    didregress (satis) (procedure), group(hospital) time(month)
    display "DID_N=" e(N) " DID_G=" e(N_clust) " DID_CTRL=" e(N_ctrl) " DID_TRT=" e(N_trt)
    display "DID_B=" _b[ATET:r1vs0.procedure] " DID_SE=" _se[ATET:r1vs0.procedure]
  ', hospdd)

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

  # Stata 19 [CAUSAL] didregress p. 8
  expect_equal(grab("DID_N"), 7368)
  expect_equal(grab("DID_G"), 46)
  expect_equal(grab("DID_CTRL"), 28)
  expect_equal(grab("DID_TRT"), 18)
  expect_equal(grab("DID_B"), 0.8479879, tolerance = 1e-6)
  expect_equal(grab("DID_SE"), 0.0321121, tolerance = 1e-6)
})
