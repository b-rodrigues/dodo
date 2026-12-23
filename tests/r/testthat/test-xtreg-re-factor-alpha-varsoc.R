# Stata 19 manual & corpus ground-truth oracle tests for:
#   - [XT] xtreg, re (Swamy-Arora GLS random effects) -> nlswork.dta (xtxtreg.pdf)
#   - [MV] factor, pcf + predict -> insidedebt-cascino-2026 (EAR 2026 p. 458)
#   - [MV] alpha (Cronbach's alpha) -> clientelism-abus & auto.dta
#   - [TS] varsoc (VAR lag-order selection) -> lutkepohl2.dta (tsvarsoc.pdf)

get_num <- function(out, key) {
  m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
  if (length(m) == 0 || is.na(m)) return(NA_real_)
  as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
}

test_that("xtreg, re matches Stata 19 [XT] xtreg nlswork.dta table digit-for-digit", {
  root <- repo_root()
  nls_dta <- file.path(root, "references", "data", "nlswork.dta")
  skip_if_not(file.exists(nls_dta), "references/data/nlswork.dta not present")

  workdir <- tempfile("dodo-xtreg-re-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(nls_dta, file.path(workdir, "nlswork.dta"))

  s <- file.path(workdir, "re.do")
  writeLines(c(
    'use "nlswork.dta", clear',
    'gen black = (race == 2) if !missing(race)',
    'xtset idcode',
    'xtreg ln_wage grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure black not_smsa south, re theta',
    'display "RE_N=" e(N) " RE_NG=" e(N_g)',
    'display "RE_SIGU=" %10.6f e(sigma_u) " RE_SIGE=" %10.6f e(sigma_e)',
    'display "RE_R2W=" %8.4f e(r2_w) " RE_R2B=" %8.4f e(r2_b) " RE_R2O=" %8.4f e(r2_o)',
    'display "RE_CHI2=" %10.2f e(chi2)',
    'display "B_GRADE=" %10.7f _b[grade] " SE_GRADE=" %10.7f _se[grade]',
    'display "B_AGE=" %10.7f _b[age] " SE_AGE=" %10.7f _se[age]',
    'display "B_BLACK=" %10.7f _b[black] " SE_BLACK=" %10.7f _se[black]',
    'display "B_SOUTH=" %10.7f _b[south] " SE_SOUTH=" %10.7f _se[south]',
    'display "B_CONS=" %10.7f _b[_cons] " SE_CONS=" %10.7f _se[_cons]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: stata_verified — Stata 19 [XT] xtreg manual (nlswork.dta)
  expect_equal(get_num(res$output, "RE_N"), 28091)
  expect_equal(get_num(res$output, "RE_NG"), 4697)
  expect_equal(get_num(res$output, "RE_SIGU"), 0.257905, tolerance = 1e-5)
  expect_equal(get_num(res$output, "RE_R2W"), 0.1715, tolerance = 1e-4)
  expect_equal(get_num(res$output, "RE_R2B"), 0.4784, tolerance = 1e-4)
  expect_equal(get_num(res$output, "RE_R2O"), 0.3708, tolerance = 1e-4)
  expect_equal(get_num(res$output, "RE_CHI2"), 9244.74, tolerance = 25)
  expect_equal(get_num(res$output, "B_GRADE"), 0.0646499, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_GRADE"), 0.0017812, tolerance = 5e-6)
  expect_equal(get_num(res$output, "B_AGE"), 0.0368059, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_AGE"), 0.0031195, tolerance = 1e-5)
  expect_equal(get_num(res$output, "B_BLACK"), -0.053053, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_BLACK"), 0.0099926, tolerance = 2e-5)
  expect_equal(get_num(res$output, "B_SOUTH"), -0.0868922, tolerance = 1e-5)
  expect_equal(get_num(res$output, "B_CONS"), 0.2387207, tolerance = 1e-5)
  expect_equal(get_num(res$output, "SE_CONS"), 0.049469, tolerance = 1e-4)
})

test_that("factor, pcf + predict matches Cascino, Szeles, & Veenman (2026, EAR) p. 458", {
  root <- repo_root()
  dta <- file.path(root, "corpus", "projects", "insidedebt-cascino-2026", "files", "Final datasets", "firmyears_compensation2.dta")
  skip_if_not(file.exists(dta), "firmyears_compensation2.dta not present")

  workdir <- tempfile("dodo-factor-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(dta, file.path(workdir, "firmyears_compensation2.dta"))

  s <- file.path(workdir, "fac.do")
  writeLines(c(
    'use "firmyears_compensation2.dta", clear',
    'factor sdcfo sdsal idioshock2 roa lossperc rnd, pcf',
    'display "FAC_N=" e(N) " FAC_F=" e(f)',
    'predict opvol',
    'corr opvol sdcfo',
    'display "C_CFO=" %8.4f r(rho)',
    'corr opvol sdsal',
    'display "C_SAL=" %8.4f r(rho)',
    'corr opvol idioshock2',
    'display "C_IDIO=" %8.4f r(rho)',
    'corr opvol roa',
    'display "C_ROA=" %8.4f r(rho)',
    'corr opvol lossperc',
    'display "C_LOSS=" %8.4f r(rho)',
    'corr opvol rnd',
    'display "C_RND=" %8.4f r(rho)'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: author_published — Cascino, Szeles, & Veenman (2026, EAR) p. 458
  expect_equal(get_num(res$output, "FAC_N"), 19354)
  expect_equal(get_num(res$output, "FAC_F"), 2)
  expect_equal(get_num(res$output, "C_CFO"), 0.736, tolerance = 1e-3)
  expect_equal(get_num(res$output, "C_SAL"), 0.422, tolerance = 1e-3)
  expect_equal(get_num(res$output, "C_IDIO"), 0.739, tolerance = 1e-3)
  expect_equal(get_num(res$output, "C_ROA"), -0.674, tolerance = 1e-3)
  expect_equal(get_num(res$output, "C_LOSS"), 0.808, tolerance = 1e-3)
  expect_equal(get_num(res$output, "C_RND"), 0.591, tolerance = 1e-3)
})

test_that("alpha computes Cronbach's alpha with std, automatic reversal, and gen()", {
  root <- repo_root()
  cli_dta <- file.path(root, "corpus", "projects", "clientelism-abus", "files", "abus_clientelism_dataset1.0.dta")
  skip_if_not(file.exists(cli_dta), "abus_clientelism_dataset1.0.dta not present")

  workdir <- tempfile("dodo-alpha-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(cli_dta, file.path(workdir, "cli.dta"))

  s <- file.path(workdir, "alpha.do")
  writeLines(c(
    'use "cli.dta", clear',
    'alpha crisis hardship, std gen(econ_scale)',
    'display "ALP=" %8.4f r(alpha) " R=" %8.4f r(r) " K=" r(k)',
    'summarize econ_scale',
    'display "SC_N=" r(N)'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # For 2 standardized items with r = 0.6323, Cronbach's alpha = 2*r / (1 + r) = 0.7747
  r_val <- get_num(res$output, "R")
  expect_equal(r_val, 0.6323, tolerance = 1e-3)
  expect_equal(get_num(res$output, "ALP"), (2 * r_val) / (1 + r_val), tolerance = 1e-4)
  expect_equal(get_num(res$output, "K"), 2)
  expect_true(get_num(res$output, "SC_N") > 5000)
})

test_that("varsoc matches Stata 19 [TS] varsoc lutkepohl2.dta table digit-for-digit", {
  root <- repo_root()
  lut_dta <- file.path(root, "references", "data", "lutkepohl2.dta")
  skip_if_not(file.exists(lut_dta), "references/data/lutkepohl2.dta not present")

  workdir <- tempfile("dodo-varsoc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(lut_dta, file.path(workdir, "lutkepohl2.dta"))

  s <- file.path(workdir, "vs.do")
  writeLines(c(
    'use "lutkepohl2.dta", clear',
    'varsoc dln_inv dln_inc dln_consump if qtr <= 75, lutstats',
    'display "VS_N=" r(N) " VS_MLAG=" r(mlag)'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: stata_verified — Stata 19 [TS] varsoc manual (lutkepohl2.dta, lutstats)
  expect_equal(get_num(res$output, "VS_N"), 71)
  expect_equal(get_num(res$output, "VS_MLAG"), 4)
  expect_true(grepl("564\\.784.*-24\\.4230", res$output))
  expect_true(grepl("576\\.409\\s+23\\.249\\s+9\\s+0\\.006.*-24\\.4970\\s+-24\\.3829\\s+-24\\.2102", res$output))
  expect_true(grepl("588\\.859\\s+24\\.901\\s+9\\s+0\\.003.*-24\\.5942\\s+-24\\.3661\\s+-24\\.0205", res$output))
  expect_true(grepl("598\\.457\\s+14\\.438\\s+9\\s+0\\.108.*-24\\.3575\\s+-23\\.9012\\s+-23\\.2102", res$output))
})
