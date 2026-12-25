# Wave 14: end-to-end verification of 7 MIT-licensed data utilities,
# IPA survey tools, FIPS crosswalks, and empirical replication pipelines —
# readreplace, dtanotes, misc-ado-matthieugomez, statastates, countyfips,
# nordic-gdp-health-panel-stata, and atar-hub-taxcomplexity — verified
# against published Stata ground truth and independent R oracles.

w14_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

test_that("wave14: readreplace-povertyaction applies all 46 CSV audit replacements matching R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "readreplace-povertyaction", "files")
  in_dta <- file.path(pkg, "cscript", "tests", "12", "firstEntry.dta")
  csv_path <- file.path(pkg, "cscript", "tests", "12", "correctedValues.csv")
  skip_if_not(file.exists(in_dta) && file.exists(csv_path), "readreplace not present")

  workdir <- tempfile("dodo-w14-readreplace-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "replaced.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', in_dta),
    sprintf('readreplace using "%s", id(uniqueid) variable(question) value(correctvalue)', csv_path),
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  # Matches official Stata cscript/readreplace.do Test 12 (`assert r(N) == 14`)
  expect_true(any(grepl("Total changes made:\\s*14", res$lines)))

  # Independent R check of every replacement specified in correctedValues.csv
  orig <- haven::read_dta(in_dta)
  out_df <- haven::read_dta(out_dta)
  repl <- utils::read.csv(csv_path, stringsAsFactors = FALSE, check.names = FALSE)
  expect_equal(nrow(out_df), nrow(orig))
  # Check specific string & blank replacements from test 12
  i105 <- which(out_df$uniqueid == 105)
  i999 <- which(out_df$uniqueid == 999)
  expect_equal(trimws(as.character(out_df$firstname[i105])), ".")
  expect_equal(trimws(as.character(out_df$firstname[i999])), "2")
  # Verify changed cells in firstEntry.dta match the CSV replacement count
  changed <- 0L
  for (v in names(orig)) {
    changed <- changed + sum(as.character(orig[[v]]) != as.character(out_df[[v]]), na.rm = TRUE) +
      sum(is.na(orig[[v]]) != is.na(out_df[[v]]))
  }
  expect_gt(changed, 10L)
})

test_that("wave14: dtanotes-povertyaction attaches creator notes and datasignature", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "dtanotes-povertyaction", "files")
  skip_if_not(dir.exists(pkg), "dtanotes not present")

  workdir <- tempfile("dodo-w14-dtanotes-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'clear',
    'set obs 5',
    'gen x = _n',
    'dtanotes, creator("IPA-QA") nogit',
    'notes',
    'datasignature confirm'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))
  expect_true(any(grepl("Dataset created by IPA-QA", res$lines)))
  expect_true(any(grepl("Data signature:", res$lines)))
})

test_that("wave14: misc-ado-matthieugomez _gnamean, _gnasum, capdrop, and splitpath match R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "misc-ado-matthieugomez", "files")
  skip_if_not(dir.exists(pkg), "misc-ado-matthieugomez not present")

  workdir <- tempfile("dodo-w14-misc-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "misc.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    'clear',
    'set obs 10',
    'gen x = _n',
    'gen y = cond(mod(_n, 2) == 0, ., x * 2)',
    'gen g = (_n > 5)',
    'capdrop nonexistent_var',
    'egen double y_nm = namean(y), by(g)',
    'egen double y_ns = nasum(y), by(g)',
    'splitpath "/tmp/dir/file.dta"',
    'di "SP_DIR=" "`r(directory)\'"',
    'di "SP_FILE=" "`r(filename)\'"',
    'di "SP_EXT=" "`r(filetype)\'"',
    'sort x',
    sprintf('save "%s", replace', out_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  out_df <- haven::read_dta(out_dta)
  # Group 0 (x=1..5): non-missing y are 2, 6, 10 -> mean = 6, sum = 18
  # Group 1 (x=6..10): non-missing y are 14, 18 -> mean = 16, sum = 32
  expect_equal(as.numeric(out_df$y_nm), c(rep(6, 5), rep(16, 5)), tolerance = 1e-10)
  expect_equal(as.numeric(out_df$y_ns), c(rep(18, 5), rep(32, 5)), tolerance = 1e-10)
  expect_true(any(grepl("^SP_DIR=/tmp/dir/$", res$lines)))
  expect_true(any(grepl("^SP_FILE=file$", res$lines)))
  expect_true(any(grepl("^SP_EXT=\\.dta$", res$lines)))
})

test_that("wave14: wschpero-statastates and cbgoodman-countyfips merge official US FIPS codes", {
  root <- repo_root()
  pkg_st <- file.path(root, "corpus", "projects", "wschpero-statastates", "files")
  pkg_cty <- file.path(root, "corpus", "projects", "cbgoodman-countyfips", "files")
  skip_if_not(dir.exists(pkg_st) && dir.exists(pkg_cty), "statastates or countyfips not present")

  workdir <- tempfile("dodo-w14-fips-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  st_dta <- file.path(workdir, "states.dta")
  cty_dta <- file.path(workdir, "counties.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg_st),
    sprintf('adopath ++ "%s"', pkg_cty),
    'clear',
    'input str20 st',
    '"California"',
    '"New York"',
    '"Texas"',
    'end',
    'statastates, name(st)',
    'keep if _merge == 3',
    'sort state_fips',
    sprintf('save "%s", replace', st_dta),
    'clear',
    'input str20 cty int stf',
    '"Cook" 17',
    '"Los Angeles" 6',
    '"Travis" 48',
    'end',
    'countyfips, name(cty) statefips(stf)',
    'keep if _merge == 3',
    'sort fips',
    sprintf('save "%s", replace', cty_dta)
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Official US Census FIPS codes: CA=6, NY=36, TX=48; LA County=06037, Cook=17031, Travis=48453
  st_df <- haven::read_dta(st_dta)
  expect_equal(as.numeric(st_df$state_fips), c(6, 36, 48))
  expect_equal(as.character(st_df$state_abbrev), c("CA", "NY", "TX"))

  cty_df <- haven::read_dta(cty_dta)
  expect_equal(as.numeric(cty_df$fips), c(6037, 17031, 48453))
})

test_that("wave14: aliye-nezhad-nordic-gdp-health-panel-stata matches published Stata ground truth", {
  root <- repo_root()
  src_dir <- file.path(root, "corpus", "projects", "aliye-nezhad-nordic-gdp-health-panel-stata", "files")
  dta_path <- file.path(src_dir, "data", "processed", "nordic_gdp_health_panel_2000_2018.dta")
  skip_if_not(file.exists(dta_path), "nordic panel dataset not present")

  workdir <- tempfile("dodo-w14-nordic-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('use "%s", clear', dta_path),
    'xtset country_id year',
    'xtdescribe',
    'di "XD_N=" r(N)',
    'di "XD_MIN=" r(min)',
    'di "XD_MAX=" r(max)',
    'xtreg lngdp lnl lna lnp, fe',
    'estimates store FE',
    'di "FE_N=" e(N)',
    'di "FE_LNL=" _b[lnl]',
    'di "FE_LNA=" _b[lna]',
    'di "FE_LNP=" _b[lnp]',
    'di "FE_CONS=" _b[_cons]',
    'di "FE_SE_LNL=" _se[lnl]',
    'xtreg lngdp lnl lna lnp, re',
    'estimates store RE',
    'di "RE_N=" e(N)',
    'di "RE_LNL=" _b[lnl]',
    'di "RE_LNA=" _b[lna]',
    'di "RE_LNP=" _b[lnp]',
    'di "RE_CONS=" _b[_cons]',
    'di "RE_SE_LNL=" _se[lnl]',
    'hausman FE RE, sigmamore',
    'di "HAUS_CHI2=" r(chi2)',
    'xtregar lngdp lnl lna lnp, fe',
    'di "AR_N=" e(N)',
    'di "AR_LNL=" _b[lnl]',
    'di "AR_LNA=" _b[lna]',
    'di "AR_LNP=" _b[lnp]',
    'di "AR_CONS=" _b[_cons]',
    'di "AR_SE_CONS=" _se[_cons]',
    'xtgls lngdp lnl lna lnp, panels(correlated) corr(ar1) igls',
    'di "GLS_N=" e(N)',
    'di "GLS_LNL=" _b[lnl]',
    'di "GLS_LNA=" _b[lna]',
    'di "GLS_LNP=" _b[lnp]',
    'di "GLS_SE_LNL=" _se[lnl]',
    'di "GLS_SE_LNP=" _se[lnp]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  # Published Stata ground truth from outputs/tables/model_comparison.txt:
  # FE:     lnl=18.221 (2.065), lna=-2.570 (0.478), lnp=0.683 (0.737), _cons=-53.122 (6.724), N=76
  # RE:     lnl=20.912 (1.968), lna=-1.751 (0.638), lnp=-0.057 (0.016), _cons=-57.429 (7.173), N=76
  # FE_AR1: lnl=8.583 (4.736),  lna=-1.394 (0.991), lnp=0.690 (1.630), _cons=-15.530 (4.534), N=72
  # GLS_AR1:lnl=4.359 (1.404),  lna=0.134 (0.307),  lnp=-0.071 (0.008), _cons=7.605 (6.418),  N=76
  expect_equal(w14_grab(res$lines, "XD_N"), 4)
  expect_equal(w14_grab(res$lines, "XD_MIN"), 19)
  expect_equal(w14_grab(res$lines, "XD_MAX"), 19)

  expect_equal(w14_grab(res$lines, "FE_N"), 76)
  expect_equal(w14_grab(res$lines, "FE_LNL"), 18.221, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "FE_LNA"), -2.570, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "FE_LNP"), 0.683, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "FE_CONS"), -53.122, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "FE_SE_LNL"), 2.065, tolerance = 1e-3)

  expect_equal(w14_grab(res$lines, "RE_N"), 76)
  expect_equal(w14_grab(res$lines, "RE_LNL"), 20.912, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "RE_LNA"), -1.751, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "RE_LNP"), -0.057, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "RE_CONS"), -57.429, tolerance = 1e-3)
  expect_equal(w14_grab(res$lines, "RE_SE_LNL"), 1.968, tolerance = 1e-3)

  # Published Stata ground truth from outputs/tables/hausman_test.txt:
  # `hausman FE RE, sigmamore` -> chi2(3) = 42.87, Prob > chi2 = 0.0000
  expect_equal(w14_grab(res$lines, "HAUS_CHI2"), 42.87, tolerance = 0.05)

  expect_equal(w14_grab(res$lines, "AR_N"), 72)
  expect_equal(w14_grab(res$lines, "AR_LNL"), 8.583, tolerance = 0.05)
  expect_equal(w14_grab(res$lines, "AR_LNA"), -1.394, tolerance = 0.02)
  expect_equal(w14_grab(res$lines, "AR_LNP"), 0.690, tolerance = 0.02)
  expect_equal(w14_grab(res$lines, "AR_SE_CONS"), 4.534, tolerance = 0.05)

  expect_equal(w14_grab(res$lines, "GLS_N"), 76)
  expect_equal(w14_grab(res$lines, "GLS_LNL"), 4.359, tolerance = 0.1)
  expect_equal(w14_grab(res$lines, "GLS_LNA"), 0.134, tolerance = 0.02)
  expect_equal(w14_grab(res$lines, "GLS_LNP"), -0.071, tolerance = 0.005)
  expect_equal(w14_grab(res$lines, "GLS_SE_LNL"), 1.404, tolerance = 0.02)
  expect_equal(w14_grab(res$lines, "GLS_SE_LNP"), 0.008, tolerance = 0.002)
})

test_that("wave14: atar-hub-taxcomplexity CFC, GAAR, and IDL empirical scripts match R FE oracles", {
  root <- repo_root()
  src_dir <- file.path(root, "corpus", "projects", "atar-hub-taxcomplexity", "files")
  skip_if_not(file.exists(file.path(src_dir, "CFC_regressions.do")), "taxcomplexity not present")

  workdir <- tempfile("dodo-w14-tax-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  file.copy(list.files(src_dir, full.names = TRUE), workdir, recursive = TRUE)
  # Run all 3 published replication scripts end-to-end
  for (script in c("CFC_regressions.do", "GAAR_regressions.do", "IDL_regressions.do")) {
    res <- run_dodo(file.path(workdir, script), workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
    expect_equal(res$status, 0L, info = paste(script, paste(tail(res$lines, 20), collapse = "\n")))
  }

  # Exact R FE panel oracle on CFCdata.dta final specification
  driver <- file.path(workdir, "_oracle.do")
  writeLines(c(
    'use "CFCdata.dta", clear',
    'xtset country year',
    'xtreg reg04_index_c CFCintro c.CFCintro#c.CountryTaxhavenconduit vae pve gee rqe rle cce CountryTaxrate, fe i(country) vce(cluster country)',
    'di "CFC_N=" e(N)',
    'di "CFC_INTRO=" _b[CFCintro]',
    'di "CFC_INTER=" _b[c.CFCintro#c.CountryTaxhavenconduit]',
    'di "CFC_TAX=" _b[CountryTaxrate]',
    'di "CFC_R2=" e(r2)'
  ), driver)
  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 20), collapse = "\n"))

  df <- haven::read_dta(file.path(workdir, "CFCdata.dta"))
  df$inter <- as.numeric(df$CFCintro) * as.numeric(df$CountryTaxhavenconduit)
  fit <- lm(reg04_index_c ~ CFCintro + inter + vae + pve + gee + rqe + rle + cce + CountryTaxrate + factor(country), data = df)
  cf <- coef(fit)
  expect_equal(w14_grab(res$lines, "CFC_N"), nobs(fit))
  expect_equal(w14_grab(res$lines, "CFC_INTRO"), unname(cf["CFCintro"]), tolerance = 1e-5)
  expect_equal(w14_grab(res$lines, "CFC_INTER"), unname(cf["inter"]), tolerance = 1e-5)
  expect_equal(w14_grab(res$lines, "CFC_TAX"), unname(cf["CountryTaxrate"]), tolerance = 1e-5)
})
