# Stata 19 manual ground-truth oracle tests for:
#   - [FN] Date functions: td(), tm(), tq(), mdy(), ym(), yq(), year(), month(), day(), quarter(), dow()
#   - [U] 11.4.3 Single-level factor notation: `2.race`
#   - [TS] dfuller (air2.dta), [TS] pperron (air2.dta), [TS] var (lutkepohl2.dta)

get_num <- function(out, key) {
  m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out, perl = TRUE))
  if (length(m) == 0 || is.na(m)) return(NA_real_)
  as.numeric(sub(paste0(key, "=\\s*"), "", m, perl = TRUE))
}

test_that("Stata date functions match Stata 19 epoch (01jan1960 = 0)", {
  workdir <- tempfile("dodo-dates-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  s <- file.path(workdir, "dates.do")
  writeLines(c(
    'display "TD0=" td(1jan1960) " TD70=" td(1jan1970) " TD2020=" td(15mar2020) " MDY=" mdy(3,15,2020)',
    'display "TQ78=" tq(1978q4) " YQ78=" yq(1978,4) " TM60=" tm(1960m1) " YM20=" ym(2020,3)',
    'display "YR=" year(td(15mar2020)) " MO=" month(td(15mar2020)) " DAY_VAL=" day(td(15mar2020)) " QTR=" quarter(td(15mar2020)) " DOW=" dow(td(1jan1960))'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  expect_equal(get_num(res$output, "TD0"), 0)
  expect_equal(get_num(res$output, "TD70"), 3653)
  expect_equal(get_num(res$output, "TD2020"), 21989)
  expect_equal(get_num(res$output, "MDY"), 21989)
  expect_equal(get_num(res$output, "TQ78"), 75)
  expect_equal(get_num(res$output, "YQ78"), 75)
  expect_equal(get_num(res$output, "TM60"), 0)
  expect_equal(get_num(res$output, "YM20"), 722)
  expect_equal(get_num(res$output, "YR"), 2020)
  expect_equal(get_num(res$output, "MO"), 3)
  expect_equal(get_num(res$output, "DAY_VAL"), 15)
  expect_equal(get_num(res$output, "QTR"), 1)
  expect_equal(get_num(res$output, "DOW"), 5) # 01jan1960 was a Friday
})

test_that("dfuller and pperron match Stata 19 air2.dta tables digit-for-digit", {
  root <- repo_root()
  air_dta <- file.path(root, "references", "data", "air2.dta")
  skip_if_not(file.exists(air_dta), "references/data/air2.dta not present")

  workdir <- tempfile("dodo-ur-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(air_dta, file.path(workdir, "air2.dta"))

  s <- file.path(workdir, "ur.do")
  writeLines(c(
    'use "air2.dta", clear',
    'tsset time',
    'dfuller air, lags(3) trend regress',
    'display "DF_N=" r(N) " DF_ZT=" %8.3f r(Zt) " DF_CV1=" %8.3f r(cv1) " DF_CV5=" %8.3f r(cv5)',
    'pperron air, lags(4) trend regress',
    'display "PP_N=" r(N) " PP_ZRHO=" %8.3f r(Zrho) " PP_ZT=" %8.3f r(Zt)'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: stata_verified — Stata 19 [TS] dfuller & [TS] pperron manuals (air2.dta)
  expect_equal(get_num(res$output, "DF_N"), 140)
  expect_equal(get_num(res$output, "DF_ZT"), -6.936, tolerance = 1e-3)
  expect_equal(get_num(res$output, "DF_CV1"), -4.027, tolerance = 0.005)
  expect_equal(get_num(res$output, "DF_CV5"), -3.445, tolerance = 0.005)
  expect_true(grepl("-0\\.5217089.*0\\.0752195", res$output))

  expect_equal(get_num(res$output, "PP_N"), 143)
  expect_equal(get_num(res$output, "PP_ZRHO"), -46.405, tolerance = 1e-3)
  expect_equal(get_num(res$output, "PP_ZT"), -5.049, tolerance = 1e-3)
  expect_true(grepl("0\\.7318116.*0\\.0578092", res$output))
})

test_that("var and single-level #.var factor match Stata 19 manuals digit-for-digit", {
  root <- repo_root()
  lut_dta <- file.path(root, "references", "data", "lutkepohl2.dta")
  nls_dta <- file.path(root, "references", "data", "nlswork.dta")
  skip_if_not(file.exists(lut_dta), "references/data/lutkepohl2.dta not present")
  skip_if_not(file.exists(nls_dta), "references/data/nlswork.dta not present")

  workdir <- tempfile("dodo-var-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  file.copy(lut_dta, file.path(workdir, "lutkepohl2.dta"))
  file.copy(nls_dta, file.path(workdir, "nlswork.dta"))

  s <- file.path(workdir, "var.do")
  writeLines(c(
    'use "lutkepohl2.dta", clear',
    'var dln_inv dln_inc dln_consump if qtr <= tq(1978q4), lutstats',
    'display "VAR_N=" e(N) " VAR_LL=" %10.3f e(ll) " VAR_AIC=" %10.5f e(aic) " VAR_HQIC=" %10.5f e(hqic) " VAR_SBIC=" %10.5f e(sbic)',
    'display "VAR_R2_1=" %8.4f e(r2_1) " VAR_R2_2=" %8.4f e(r2_2) " VAR_R2_3=" %8.4f e(r2_3)',
    'display "VAR_B1=" %10.7f _b[dln_inv:L1.dln_inv] " VAR_B2=" %10.7f _b[dln_inv:L2.dln_inv] " VAR_B3=" %10.7f _b[dln_inc:L1.dln_inv]',
    'use "nlswork.dta", clear',
    'xtset idcode',
    'xtreg ln_wage grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, re',
    'display "RACE2_B=" %10.6f _b[2.race]'
  ), s)

  res <- run_dodo(s, workdir = workdir, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)

  # Provenance: stata_verified — Stata 19 [TS] var (lutkepohl2.dta) & [XT] xtreg (nlswork.dta)
  expect_equal(get_num(res$output, "VAR_N"), 73)
  expect_equal(get_num(res$output, "VAR_LL"), 606.307, tolerance = 1e-3)
  expect_equal(get_num(res$output, "VAR_AIC"), -24.63163, tolerance = 1e-5)
  expect_equal(get_num(res$output, "VAR_HQIC"), -24.40656, tolerance = 1e-5)
  expect_equal(get_num(res$output, "VAR_SBIC"), -24.06686, tolerance = 1e-5)
  expect_equal(get_num(res$output, "VAR_R2_1"), 0.1286, tolerance = 1e-4)
  expect_equal(get_num(res$output, "VAR_R2_2"), 0.1142, tolerance = 1e-4)
  expect_equal(get_num(res$output, "VAR_R2_3"), 0.2513, tolerance = 1e-4)
  expect_equal(get_num(res$output, "VAR_B1"), -0.3196318, tolerance = 1e-6)
  expect_equal(get_num(res$output, "VAR_B2"), -0.1605508, tolerance = 1e-6)
  expect_equal(get_num(res$output, "VAR_B3"), 0.0439309, tolerance = 1e-6)
  expect_equal(get_num(res$output, "RACE2_B"), -0.053053, tolerance = 1e-5)
})
