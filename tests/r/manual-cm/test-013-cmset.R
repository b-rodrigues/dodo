# Stata 19 Choice Models Reference Manual — cmset
# https://www.stata.com/manuals/cmcmset.pdf

test_that("CM manual 013 cmset: example 1 cross-sectional and save/use persistence", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      'display "R_NCASES=" r(n_cases)',
      'display "R_ALTMIN=" r(n_alt_min)',
      'display "R_ALTAVG=" %12.6f r(n_alt_avg)',
      'display "R_ALTMAX=" r(n_alt_max)',
      'display "R_CASEID=" r(caseid)',
      'display "R_ALTVAR=" r(altvar)',
      'display "R_AMIN=" r(altvar_min)',
      'display "R_AMAX=" r(altvar_max)',
      "save carchoice_cmset, replace",
      "use carchoice_cmset, clear",
      'display "EX1_REQUERY"',
      "cmset",
      'display "EX1_CS"',
      "cmchoiceset"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: alternatives are unbalanced across choice sets")
  expect_manual_output_match(res, "Case ID variable:\\s+consumerid")
  expect_manual_output_match(res, "Alternatives variable:\\s+car")
  expect_equal(manual_num(res, "R_NCASES"), 885)
  expect_equal(manual_num(res, "R_ALTMIN"), 3)
  expect_manual_num_approx(res, "R_ALTAVG", 3160 / 885, tol = 1e-4)
  expect_equal(manual_num(res, "R_ALTMAX"), 4)
  expect_equal(manual_tag(res, "R_CASEID"), "consumerid")
  expect_equal(manual_tag(res, "R_ALTVAR"), "car")
  expect_equal(manual_num(res, "R_AMIN"), 1)
  expect_equal(manual_num(res, "R_AMAX"), 4)

  sq <- manual_section(res, "EX1_REQUERY", "EX1_CS")
  expect_manual_output_match(sq, "Case ID variable:\\s+consumerid")
  expect_manual_output_match(sq, "Alternatives variable:\\s+car")

  scs <- manual_section(res, "EX1_CS")
  expect_manual_row_approx(scs, "^\\s*1 2 3\\s+", c(380, 42.94, 42.94), tol = 0.01)
  expect_manual_row_approx(scs, "^\\s*1 2 3 4\\s+", c(505, 57.06, 100.00), tol = 0.01)
  expect_manual_row_approx(scs, "^\\s*Total\\s+", c(885, 100.00), tol = 0.01)
})

test_that("CM manual 013 cmset: example 2 data errors, force, cmsample, noalternatives", {
  res <- run_manual_example(
    c(
      'use "carchoice_errors.dta", clear',
      'display "EX2_ERR"',
      "capture noisily cmset consumerid car",
      'display "ERR_RC=" _rc',
      'display "EX2_FORCE"',
      "cmset consumerid car, force",
      "cmsample, generate(flag)",
      "list consumerid car flag if flag != 0, sepby(consumerid) abbr(10)",
      'display "EX2_NOALT"',
      "cmset consumerid, noalternatives",
      'display "NOALT_CASEID=" r(caseid)',
      'display "EX2_CLEAR"',
      "cmset, clear",
      "capture noisily cmset",
      'display "AFTER_CLEAR_RC=" _rc'
    ),
    data = "carchoice_errors"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  se <- manual_section(res, "EX2_ERR", "EX2_FORCE")
  expect_equal(manual_num(se, "ERR_RC"), 459)
  expect_manual_output_match(se, "at least one choice set has more than one instance of the same alternative")

  sf <- manual_section(res, "EX2_FORCE", "EX2_NOALT")
  expect_manual_output_match(sf, "Case ID variable:\\s+consumerid")
  expect_manual_output_match(sf, "Alternatives variable:\\s+car")
  expect_manual_row_approx(sf, "observations included\\s+", c(3153, 99.78, 99.78), tol = 0.01)
  expect_manual_row_approx(sf, "repeated alternatives within case\\*\\s+", c(7, 0.22, 100.00), tol = 0.01)
  expect_manual_row_approx(sf, "^\\s*Total\\s+", c(3160, 100.00), tol = 0.01)
  expect_manual_output_match(sf, "111\\s+American\\s+repeated alternatives within case\\*")
  expect_manual_output_match(sf, "290\\s+Korean\\s+repeated alternatives within case\\*")

  sn <- manual_section(res, "EX2_NOALT", "EX2_CLEAR")
  expect_manual_output_match(sn, "Case ID variable:\\s+consumerid")
  expect_manual_output_match(sn, "Alternatives variable:\\s+<none>")
  expect_equal(manual_tag(sn, "NOALT_CASEID"), "consumerid")

  sc <- manual_section(res, "EX2_CLEAR")
  expect_true(manual_num(sc, "AFTER_CLEAR_RC") != 0)
})

test_that("CM manual 013 cmset: example 3 panel choice data and auto xtset", {
  res <- run_manual_example(
    c(
      'use "transport.dta", clear',
      'display "EX3_PANEL"',
      "cmset id t alt",
      'display "R_CASEID=" r(caseid)',
      'display "R_ALTVAR=" r(altvar)',
      'display "R_ORIGP=" r(origpanelvar)',
      'display "R_PANEL=" r(panelvar)',
      'display "R_TIME=" r(timevar)',
      'display "R_BAL=" r(balanced)',
      'display "R_IMIN=" r(imin)',
      'display "R_IMAX=" r(imax)',
      'display "R_TMIN=" r(tmin)',
      'display "R_TMAX=" r(tmax)',
      'display "R_TDELTA=" r(tdelta)',
      'display "R_GAPS=" r(gaps)',
      "sort id t alt",
      "list id t alt _caseid _panelaltid if inlist(id, 1, 2), sepby(t) abbr(11)",
      'display "EX3_XTSET"',
      "xtset",
      'display "EX3_PANEL_NOALT"',
      'use "transport.dta", clear',
      "cmset id t, noalternatives",
      "capture noisily xtset",
      'display "XT_NOALT_RC=" _rc'
    ),
    data = "transport"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sp <- manual_section(res, "EX3_PANEL", "EX3_XTSET")
  expect_manual_output_match(sp, "note: case identifier _caseid generated from id and t\\.")
  expect_manual_output_match(sp, "note: panel by alternatives identifier _panelaltid generated from id and alt\\.")
  expect_manual_output_match(sp, "Panel data: Panels id and time t")
  expect_manual_output_match(sp, "Case ID variable: _caseid")
  expect_manual_output_match(sp, "Alternatives variable: alt")
  expect_manual_output_match(sp, "Panel by alternatives variable: _panelaltid \\(strongly balanced\\)")
  expect_manual_output_match(sp, "Time variable: t, 1 to 3")
  expect_manual_output_match(sp, "Delta: 1 unit")
  expect_manual_output_match(sp, "Note: Data have been xtset\\.")
  expect_equal(manual_tag(sp, "R_CASEID"), "_caseid")
  expect_equal(manual_tag(sp, "R_ALTVAR"), "alt")
  expect_equal(manual_tag(sp, "R_ORIGP"), "id")
  expect_equal(manual_tag(sp, "R_PANEL"), "_panelaltid")
  expect_equal(manual_tag(sp, "R_TIME"), "t")
  expect_equal(manual_tag(sp, "R_BAL"), "strongly balanced")
  expect_equal(manual_num(sp, "R_IMIN"), 1)
  expect_equal(manual_num(sp, "R_IMAX"), 2000)
  expect_equal(manual_num(sp, "R_TMIN"), 1)
  expect_equal(manual_num(sp, "R_TMAX"), 3)
  expect_equal(manual_num(sp, "R_TDELTA"), 1)
  expect_equal(manual_num(sp, "R_GAPS"), 0)
  expect_manual_row_approx(sp, "^\\s*1\\.\\s+1\\s+1\\s+Car\\s+", c(1, 1), tol = 0)
  expect_manual_row_approx(sp, "^\\s*4\\.\\s+1\\s+1\\s+Walk\\s+", c(1, 4), tol = 0)
  expect_manual_row_approx(sp, "^\\s*5\\.\\s+1\\s+2\\s+Car\\s+", c(2, 1), tol = 0)
  expect_manual_row_approx(sp, "^\\s*13\\.\\s+2\\s+1\\s+Car\\s+", c(4, 5), tol = 0)
  expect_manual_row_approx(sp, "^\\s*24\\.\\s+2\\s+3\\s+Walk\\s+", c(6, 8), tol = 0)

  sx <- manual_section(res, "EX3_XTSET", "EX3_PANEL_NOALT")
  expect_manual_output_match(sx, "Panel variable: _panelaltid \\(strongly balanced\\)")
  expect_manual_output_match(sx, "Time variable: t, 1 to 3")

  sn <- manual_section(res, "EX3_PANEL_NOALT")
  expect_manual_output_match(sn, "note: case identifier _caseid generated from id and t\\.")
  expect_manual_output_match(sn, "Alternatives variable: <none>")
  expect_equal(manual_num(sn, "XT_NOALT_RC"), 459)
})
