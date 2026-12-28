# Stata 19 Adaptive Designs Reference Manual — gsbounds
# https://www.stata.com/manuals/adaptgsbounds.pdf
#
# Examples 1-10: classical Pocock, O'Brien-Fleming, and Wang-Tsiatis
# efficacy bounds; binding and nonbinding futility bounds; one-sided tests;
# error-spending bounds (errobfleming, kdemets, hsdecani, errpocock);
# unevenly spaced looks; and futility-only stopping.

gsbounds_display <- function(command, prefix) {
  c(
    command,
    sprintf('display "%s_CMD=" r(cmd)', prefix),
    sprintf('display "%s_ALPHA=" %%16.12g r(alpha)', prefix),
    sprintf('display "%s_BETA=" %%16.12g r(beta)', prefix),
    sprintf('display "%s_POWER=" %%16.12g r(power)', prefix),
    sprintf('display "%s_NLOOKS=" %%16.12g r(nlooks)', prefix),
    sprintf('display "%s_STOP=" %%16.12g r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" %%16.12g r(onesided)', prefix),
    sprintf('display "%s_BINDING=" %%16.12g r(binding)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_INFO_RATIO=" %%16.12g r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" %%16.12g r(z_fixed)', prefix)
  )
}

gsbounds_aspent_tags <- function(prefix, matrix_name = "aspent", nlooks = 5L) {
  vapply(seq_len(nlooks), function(k) {
    sprintf('display "%s_A%d=" %%16.12g el(r(%s),%d,1)', prefix, k, matrix_name, k)
  }, character(1))
}

test_that("gsbounds: example 1 two-sided Pocock efficacy bounds", {
  res <- run_manual_example(c(
    gsbounds_display("gsbounds, efficacy(pocock) nlooks(5)", "E1"),
    'display "E1_BND_ROWS=" %16.12g rowsof(r(bounds))',
    'display "E1_INFO1=" %16.12g el(r(info_frac),1,1)',
    'display "E1_INFO5=" %16.12g el(r(info_frac),5,1)'
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2286")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  fracs <- c("0.20", "0.40", "0.60", "0.80", "1.00")
  for (look in 1:5) {
    expect_manual_output_match(
      res,
      manual_gs_row_regex(look, c(fracs[look], "-2.4132", "2.4132", "0.0158"))
    )
  }

  expect_identical(manual_tag(res, "E1_CMD"), "gsbounds")
  expect_equal(manual_num(res, "E1_ALPHA"), 0.05)
  expect_equal(manual_num(res, "E1_BETA"), 0.2)
  expect_equal(manual_num(res, "E1_POWER"), 0.8)
  expect_equal(manual_num(res, "E1_NLOOKS"), 5)
  expect_equal(manual_num(res, "E1_STOP"), 1)
  expect_equal(manual_num(res, "E1_ONESIDED"), 0)
  expect_equal(manual_num(res, "E1_BINDING"), 0)
  expect_identical(manual_tag(res, "E1_DIRECTION"), "two-sided")
  expect_identical(manual_tag(res, "E1_EFFBND"), "pocock")
  expect_equal(manual_num(res, "E1_INFO_RATIO"), 1.2286, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_Z_FIXED"), 1.959964, tolerance = 5e-4)
  expect_equal(manual_num(res, "E1_BND_ROWS"), 5)
  expect_equal(manual_num(res, "E1_INFO1"), 0.2, tolerance = 1e-6)
  expect_equal(manual_num(res, "E1_INFO5"), 1.0, tolerance = 1e-6)
})

test_that("gsbounds: example 2 two-sided O'Brien-Fleming efficacy bounds", {
  res <- run_manual_example(c(
    gsbounds_display("gsbounds, efficacy(obfleming) nlooks(5) graphbounds", "E2"),
    'graph export "bounds.svg", replace'
  ), allow_gui_noop = FALSE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*O.*Brien.*Fleming")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0284")
  rows <- list(
    c("0.20", "-4.5617", "4.5617", "0.0000"),
    c("0.40", "-3.2256", "3.2256", "0.0013"),
    c("0.60", "-2.6337", "2.6337", "0.0084"),
    c("0.80", "-2.2809", "2.2809", "0.0226"),
    c("1.00", "-2.0401", "2.0401", "0.0413")
  )
  for (look in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(look, rows[[look]]))
  }
  expect_identical(manual_tag(res, "E2_EFFBND"), "obfleming")
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0284, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_NLOOKS"), 5)
  expect_manual_plot_saved(res, "bounds.svg")
})

test_that("gsbounds: example 3 two-sided Wang-Tsiatis efficacy bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, efficacy(wtsiatis(0.25)) nlooks(5) graphbounds", "E3"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Wang.*Tsiatis.*0\\.2500")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0718")
  rows <- list(
    c("0.20", "-3.1941", "3.1941", "0.0014"),
    c("0.40", "-2.6859", "2.6859", "0.0072"),
    c("0.60", "-2.4270", "2.4270", "0.0152"),
    c("0.80", "-2.2586", "2.2586", "0.0239"),
    c("1.00", "-2.1360", "2.1360", "0.0327")
  )
  for (look in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(look, rows[[look]]))
  }
  expect_identical(manual_tag(res, "E3_EFFBND"), "wtsiatis")
  expect_equal(manual_num(res, "E3_INFO_RATIO"), 1.0718, tolerance = 5e-4)
})

test_that("gsbounds: example 4 binding futility bounds and stored parameters", {
  res <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, efficacy(wtsiatis(0.25)) futility(obfleming, binding) nlooks(5) graphbounds",
      "E4"
    ),
    'display "E4_EFFPARAM=" %16.12g r(effparam)',
    'display "E4_FUTPARAM=" %16.12g r(futparam)',
    'display "E4_FUTBND=" r(futbnd)',
    'display "E4_BSPENT_ROWS=" %16.12g rowsof(r(bspent))',
    'display "E4_ASPENT5=" %16.12g el(r(aspent),5,1)',
    'display "E4_BND_COLS=" %16.12g colsof(r(bounds))',
    'display "E4_FUT1_MISS=" %16.12g missing(el(r(bounds),1,3))'
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Wang.*Tsiatis.*0\\.2500")
  expect_manual_output_match(res, "Futility:\\s*O.*Brien.*Fleming,\\s*binding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1961")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.20", "-3.0960", "3.0960", "0.0020", ".", ".", ".")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.40", "-2.6034", "2.6034", "0.0092", "-0.3669", "0.3669", "0.7137")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.60", "-2.3525", "2.3525", "0.0186", "-1.0907", "1.0907", "0.2754")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.80", "-2.1892", "2.1892", "0.0286", "-1.6297", "1.6297", "0.1032")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("1.00", "-2.0704", "2.0704", "0.0384", "-2.0704", "2.0704", "0.0384")))

  expect_equal(manual_num(res, "E4_STOP"), 2)
  expect_equal(manual_num(res, "E4_BINDING"), 1)
  expect_identical(manual_tag(res, "E4_EFFBND"), "wtsiatis")
  expect_identical(manual_tag(res, "E4_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "E4_EFFPARAM"), 0.25, tolerance = 1e-8)
  expect_equal(manual_num(res, "E4_INFO_RATIO"), 1.1961, tolerance = 5e-4)
  expect_equal(manual_num(res, "E4_NLOOKS"), 5)
  expect_identical(manual_tag(res, "E4_DIRECTION"), "two-sided")
  expect_equal(manual_num(res, "E4_BSPENT_ROWS"), 5)
  expect_equal(manual_num(res, "E4_ASPENT5"), 0.05, tolerance = 1e-5)
  expect_equal(manual_num(res, "E4_BND_COLS"), 4)
  expect_equal(manual_num(res, "E4_FUT1_MISS"), 1)
})

test_that("gsbounds: example 5 nonbinding futility leaves efficacy bounds unchanged", {
  res <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, efficacy(wtsiatis(0.25)) futility(obfleming) nlooks(5)",
      "E5"
    ),
    'display "E5_FUTBND=" r(futbnd)',
    'display "E5_AFSTOP5=" %16.12g el(r(aspent_fstop),5,1)',
    'display "E5_ANOFSTOP5=" %16.12g el(r(aspent_nofstop),5,1)',
    'display "E5_BSPENT_ROWS=" %16.12g rowsof(r(bspent))'
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*O.*Brien.*Fleming,\\s*nonbinding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2507")
  # Efficacy bounds match example 3 (nonbinding futility does not change them).
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.20", "-3.1941", "3.1941", "0.0014", ".", ".", ".")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.40", "-2.6859", "2.6859", "0.0072", "-0.4050", "0.4050", "0.6855")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.60", "-2.4270", "2.4270", "0.0152", "-1.1396", "1.1396", "0.2544")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.80", "-2.2586", "2.2586", "0.0239", "-1.6875", "1.6875", "0.0915")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("1.00", "-2.1360", "2.1360", "0.0327", "-2.1360", "2.1360", "0.0327")))

  expect_equal(manual_num(res, "E5_STOP"), 2)
  expect_equal(manual_num(res, "E5_BINDING"), 0)
  expect_identical(manual_tag(res, "E5_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "E5_INFO_RATIO"), 1.2507, tolerance = 5e-4)
  expect_equal(manual_num(res, "E5_ANOFSTOP5"), 0.05, tolerance = 1e-5)
  expect_lt(manual_num(res, "E5_AFSTOP5"), 0.05)
  expect_equal(manual_num(res, "E5_BSPENT_ROWS"), 5)
})

test_that("gsbounds: example 6 one-sided O'Brien-Fleming efficacy bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, alpha(0.025) efficacy(obfleming) nlooks(5) upper graphbounds",
    "E6"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(upper one-sided\\)")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0284")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*1\\.9600")
  rows <- list(
    c("0.20", "4.5617", "0.0000"),
    c("0.40", "3.2256", "0.0006"),
    c("0.60", "2.6337", "0.0042"),
    c("0.80", "2.2809", "0.0113"),
    c("1.00", "2.0401", "0.0207")
  )
  for (look in 1:5) {
    expect_manual_output_match(res, manual_gs_row_regex(look, rows[[look]]))
  }
  expect_equal(manual_num(res, "E6_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E6_BETA"), 0.2)
  expect_equal(manual_num(res, "E6_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E6_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E6_Z_FIXED"), 1.959964, tolerance = 5e-4)
  expect_equal(manual_num(res, "E6_INFO_RATIO"), 1.0284, tolerance = 5e-4)
})

test_that("gsbounds: example 7 classical O'Brien-Fleming r(aspent)", {
  res_classic <- run_manual_example(c(
    "gsbounds, alpha(0.025) efficacy(obfleming) nlooks(5) upper",
    "matrix list r(aspent)",
    gsbounds_aspent_tags("CLASSIC")
  ))

  expect_identical(res_classic$status, 0L, info = res_classic$output)
  expect_manual_output_match(res_classic, "r\\(aspent\\)\\[5,1\\]")
  expect_manual_output_match(res_classic, "Look 1(?:\\s*\\|\\s*|\\s+)2\\.537e-06")
  expect_manual_output_match(res_classic, "Look 2(?:\\s*\\|\\s*|\\s+)\\.00062953")
  expect_manual_output_match(res_classic, "Look 3(?:\\s*\\|\\s*|\\s+)\\.0044518")
  expect_manual_output_match(res_classic, "Look 4(?:\\s*\\|\\s*|\\s+)\\.012792(?:29|3)")
  expect_manual_output_match(res_classic, "Look 5(?:\\s*\\|\\s*|\\s+)\\.025")
  expect_equal(manual_num(res_classic, "CLASSIC_A1"), 2.537e-06, tolerance = 2e-8)
  expect_equal(manual_num(res_classic, "CLASSIC_A2"), 0.00062953, tolerance = 5e-8)
  expect_equal(manual_num(res_classic, "CLASSIC_A3"), 0.0044518, tolerance = 5e-7)
  expect_equal(manual_num(res_classic, "CLASSIC_A4"), 0.01279229, tolerance = 5e-7)
  expect_equal(manual_num(res_classic, "CLASSIC_A5"), 0.025, tolerance = 1e-8)
})

test_that("gsbounds: example 7 error-spending O'Brien-Fleming r(aspent)", {
  res_espend <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, alpha(0.025) efficacy(errobfleming) nlooks(5) upper graphbounds",
      "ERR"
    ),
    "matrix list r(aspent)",
    gsbounds_aspent_tags("ESPEND")
  ))

  expect_identical(res_espend$status, 0L, info = res_espend$output)
  expect_manual_output_match(res_espend, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res_espend, "Info\\. ratio\\s*=\\s*1\\.0247")
  expect_manual_output_match(res_espend, manual_gs_row_regex(1, c("0.20", "4.8769", "0.0000")))
  expect_manual_output_match(res_espend, manual_gs_row_regex(2, c("0.40", "3.3570", "0.0004")))
  expect_manual_output_match(res_espend, manual_gs_row_regex(3, c("0.60", "2.6803", "0.0037")))
  expect_manual_output_match(res_espend, manual_gs_row_regex(4, c("0.80", "2.2898", "0.0110")))
  expect_manual_output_match(res_espend, manual_gs_row_regex(5, c("1.00", "2.0310", "0.0211")))
  expect_manual_output_match(res_espend, "r\\(aspent\\)\\[5,1\\]")
  expect_manual_output_match(res_espend, "Look 1(?:\\s*\\|\\s*|\\s+)5\\.389e-07")
  expect_manual_output_match(res_espend, "Look 2(?:\\s*\\|\\s*|\\s+)\\.00039415")
  expect_manual_output_match(res_espend, "Look 3(?:\\s*\\|\\s*|\\s+)\\.00380806")
  expect_manual_output_match(res_espend, "Look 4(?:\\s*\\|\\s*|\\s+)\\.01221179")
  expect_manual_output_match(res_espend, "Look 5(?:\\s*\\|\\s*|\\s+)\\.025")
  expect_equal(manual_num(res_espend, "ESPEND_A1"), 5.389e-07, tolerance = 2e-9)
  expect_equal(manual_num(res_espend, "ESPEND_A2"), 0.00039415, tolerance = 5e-8)
  expect_equal(manual_num(res_espend, "ESPEND_A3"), 0.00380806, tolerance = 5e-7)
  expect_equal(manual_num(res_espend, "ESPEND_A4"), 0.01221179, tolerance = 5e-7)
  expect_equal(manual_num(res_espend, "ESPEND_A5"), 0.025, tolerance = 1e-8)
  expect_identical(manual_tag(res_espend, "ERR_EFFBND"), "errobfleming")
  expect_equal(manual_num(res_espend, "ERR_INFO_RATIO"), 1.0247, tolerance = 5e-4)
})

test_that("gsbounds: example 8 one-sided lower error-spending efficacy and futility", {
  res <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, alpha(0.025) power(0.9) efficacy(kdemets(3)) futility(hsdecani(1)) nlooks(3) lower graphbounds",
      "E8"
    ),
    'display "E8_EFFPARAM=" %16.12g r(effparam)',
    'display "E8_FUTPARAM=" %16.12g r(futparam)',
    'display "E8_FUTBND=" r(futbnd)'
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(lower one-sided\\)")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending Kim.*DeMets,\\s*rho = 3\\.0000")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = 1\\.0000")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2315")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*-1\\.9600")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "-3.1130", "0.0009", "-0.3798", "0.3521")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.67", "-2.4619", "0.0069", "-1.3016", "0.0965")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("1.00", "-2.0087", "0.0223", "-2.0087", "0.0223")))

  expect_equal(manual_num(res, "E8_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E8_POWER"), 0.9)
  expect_equal(manual_num(res, "E8_BETA"), 0.1)
  expect_equal(manual_num(res, "E8_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E8_DIRECTION"), "lower")
  expect_equal(manual_num(res, "E8_STOP"), 2)
  expect_equal(manual_num(res, "E8_BINDING"), 0)
  expect_identical(manual_tag(res, "E8_EFFBND"), "kdemets")
  expect_identical(manual_tag(res, "E8_FUTBND"), "hsdecani")
  expect_equal(manual_num(res, "E8_EFFPARAM"), 3)
  expect_equal(manual_num(res, "E8_FUTPARAM"), 1)
  expect_equal(manual_num(res, "E8_INFO_RATIO"), 1.2315, tolerance = 5e-4)
  expect_equal(manual_num(res, "E8_Z_FIXED"), -1.959964, tolerance = 5e-4)
})

test_that("gsbounds: example 9 uneven information levels with error-spending bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, alpha(0.025) power(0.9) efficacy(kdemets(3)) futility(hsdecani(1)) information(1 1.5 2 3) lower graphbounds",
    "E9"
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2456")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.33", "-3.1130", "0.0009", "-0.3916", "0.3477")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.50", "-2.7889", "0.0026", "-0.7827", "0.2169")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.67", "-2.5133", "0.0060", "-1.2002", "0.1150")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("1.00", "-2.0120", "0.0221", "-2.0120", "0.0221")))

  expect_equal(manual_num(res, "E9_NLOOKS"), 4)
  expect_equal(manual_num(res, "E9_INFO_RATIO"), 1.2456, tolerance = 5e-4)
  expect_identical(manual_tag(res, "E9_DIRECTION"), "lower")
  expect_equal(manual_num(res, "E9_ONESIDED"), 1)
  expect_equal(manual_num(res, "E9_BINDING"), 0)
  expect_equal(manual_num(res, "E9_STOP"), 2)
})

test_that("gsbounds: example 10 one-sided error-spending Pocock futility-only bounds", {
  res <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, alpha(0.025) futility(errpocock) nlooks(5) upper graphbounds",
      "E10"
    ),
    'display "E10_FUTBND=" r(futbnd)',
    gsbounds_aspent_tags("E10_ANF", matrix_name = "aspent_nofstop", nlooks = 5L),
    'display "E10_BND_COLS=" %16.12g colsof(r(bounds))',
    'display "E10_EFF1_IS_Z=" %16.12g (el(r(bounds),1,1) == .z)',
    'display "E10_FUT1=" %16.12g el(r(bounds),1,2)'
  ))

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*Error-spending Pocock style,\\s*nonbinding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.3060")
  expect_manual_output_match(res, manual_gs_row_regex(1, c("0.20", "-0.1307", "0.5520")))
  expect_manual_output_match(res, manual_gs_row_regex(2, c("0.40", "0.5751", "0.2826")))
  expect_manual_output_match(res, manual_gs_row_regex(3, c("0.60", "1.1163", "0.1321")))
  expect_manual_output_match(res, manual_gs_row_regex(4, c("0.80", "1.5672", "0.0585")))
  expect_manual_output_match(res, manual_gs_row_regex(5, c("1.00", "1.9600", "0.0250", "1.9600", "0.0250")))

  expect_equal(manual_num(res, "E10_STOP"), 0)
  expect_equal(manual_num(res, "E10_BINDING"), 0)
  expect_equal(manual_num(res, "E10_NLOOKS"), 5)
  expect_identical(manual_tag(res, "E10_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E10_ONESIDED"), 1)
  expect_equal(manual_num(res, "E10_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E10_POWER"), 0.8)
  expect_equal(manual_num(res, "E10_INFO_RATIO"), 1.3060, tolerance = 5e-4)
  expect_identical(manual_tag(res, "E10_FUTBND"), "errpocock")
  expect_equal(manual_num(res, "E10_ANF_A1"), 0)
  expect_equal(manual_num(res, "E10_ANF_A2"), 0)
  expect_equal(manual_num(res, "E10_ANF_A3"), 0)
  expect_equal(manual_num(res, "E10_ANF_A4"), 0)
  expect_equal(manual_num(res, "E10_ANF_A5"), 0.025, tolerance = 1e-8)
  # One-sided futility-only r(bounds) has 2 columns [Eff:Upper, Fut:Upper]:
  # interim efficacy critical values are stored as .z (Stata 19 manual p. 28).
  expect_equal(manual_num(res, "E10_BND_COLS"), 2)
  expect_equal(manual_num(res, "E10_EFF1_IS_Z"), 1)
  expect_equal(manual_num(res, "E10_FUT1"), -0.1307, tolerance = 5e-4)
})

# ---------------------------------------------------------------------------
# Independent R oracle tests
# ---------------------------------------------------------------------------

test_that("gsbounds oracle: classical Wang-Tsiatis efficacy bounds and information ratios", {
  t5 <- (1:5) / 5

  pocock <- manual_classical_efficacy(t5, 0.5, 0.05, 0.8, two_sided = TRUE)
  expect_equal(pocock$bounds, rep(2.4132, 5), tolerance = 5e-4)
  expect_equal(pocock$info_ratio, 1.2286, tolerance = 5e-4)
  expect_equal(manual_z_pvalue(pocock$bounds, "two-sided"),
               rep(0.0158, 5), tolerance = 1e-4)

  obf <- manual_classical_efficacy(t5, 0.0, 0.05, 0.8, two_sided = TRUE)
  expect_equal(obf$bounds, c(4.5617, 3.2256, 2.6337, 2.2809, 2.0401),
               tolerance = 5e-4)
  expect_equal(obf$info_ratio, 1.0284, tolerance = 5e-4)

  wt <- manual_classical_efficacy(t5, 0.25, 0.05, 0.8, two_sided = TRUE)
  expect_equal(wt$bounds, c(3.1941, 2.6859, 2.4270, 2.2586, 2.1360),
               tolerance = 5e-4)
  expect_equal(wt$info_ratio, 1.0718, tolerance = 5e-4)

  upper <- manual_classical_efficacy(t5, 0.0, 0.025, 0.8, two_sided = FALSE)
  expect_equal(upper$bounds, c(4.5617, 3.2256, 2.6337, 2.2809, 2.0401),
               tolerance = 5e-4)
  expect_equal(upper$info_ratio, 1.0284, tolerance = 5e-4)
  expect_equal(manual_z_pvalue(upper$bounds, "upper"),
               c(0.0000, 0.0006, 0.0042, 0.0113, 0.0207),
               tolerance = 5e-4)
})

test_that("gsbounds oracle: binding and nonbinding classical futility solved independently", {
  t <- (1:5) / 5

  # Example 4: binding Wang-Tsiatis efficacy + O'Brien-Fleming futility.
  d4 <- manual_classical_design(t, delta_e = 0.25, delta_f = 0,
                                alpha = 0.05, power = 0.8,
                                two_sided = TRUE, binding = TRUE)
  expect_equal(d4$info_ratio, 1.1961, tolerance = 5e-4)
  expect_equal(d4$eff, c(3.0960, 2.6034, 2.3525, 2.1892, 2.0704), tolerance = 5e-4)
  expect_lt(d4$fut[1], 0)                        # futility bound invalid at look 1
  expect_equal(d4$fut[-1], c(0.3669, 1.0907, 1.6297, 2.0704), tolerance = 5e-4)

  # Example 5: nonbinding futility keeps the example 3 efficacy bounds.
  d5 <- manual_classical_design(t, delta_e = 0.25, delta_f = 0,
                                alpha = 0.05, power = 0.8,
                                two_sided = TRUE, binding = FALSE)
  expect_equal(d5$info_ratio, 1.2507, tolerance = 5e-4)
  expect_equal(d5$eff, c(3.1941, 2.6859, 2.4270, 2.2586, 2.1360), tolerance = 5e-4)
  expect_lt(d5$fut[1], 0)
  expect_equal(d5$fut[-1], c(0.4050, 1.1396, 1.6875, 2.1360), tolerance = 5e-4)
})

test_that("gsbounds oracle: error-spending designs solved independently", {
  t <- (1:5) / 5

  # Example 7: classical vs error-spending O'Brien-Fleming one-sided alpha 0.025.
  classic <- manual_classical_efficacy(t, 0, 0.025, 0.8, two_sided = FALSE)
  pc <- manual_gs_probs(t, rep(-Inf, 5), classic$eff, ignore_futility = TRUE, mu = 0)
  expect_equal(cumsum(pc$eff),
               c(2.537e-06, 0.00062953, 0.0044518, 0.01279229, 0.025),
               tolerance = 1e-6, scale = 1)

  es7 <- manual_es_efficacy(t, "obfleming", 0.025, 0.8, two_sided = FALSE)
  expect_equal(es7$aspent,
               c(5.389e-07, 0.00039415, 0.00380806, 0.01221179, 0.025),
               tolerance = 1e-7)
  expect_equal(es7$eff, c(4.8769, 3.3570, 2.6803, 2.2898, 2.0310), tolerance = 5e-4)
  expect_equal(es7$info_ratio, 1.0247, tolerance = 5e-4)

  # Example 8: Kim-DeMets efficacy and Hwang-Shih-de-Cani nonbinding futility.
  t3 <- (1:3) / 3
  d8 <- manual_es_design(t3, eff_kind = "kdemets", fut_kind = "hsdecani",
                         alpha = 0.025, power = 0.9, two_sided = FALSE,
                         binding = FALSE, eff_rho = 3, fut_gamma = 1)
  expect_equal(-d8$eff, c(-3.1130, -2.4619, -2.0087), tolerance = 5e-4)
  expect_equal(-d8$fut, c(-0.3798, -1.3016, -2.0087), tolerance = 5e-4)
  expect_equal(d8$info_ratio, 1.2315, tolerance = 5e-4)

  # Example 9: uneven information levels (1, 1.5, 2, 3).
  t4 <- c(1, 1.5, 2, 3) / 3
  d9 <- manual_es_design(t4, eff_kind = "kdemets", fut_kind = "hsdecani",
                         alpha = 0.025, power = 0.9, two_sided = FALSE,
                         binding = FALSE, eff_rho = 3, fut_gamma = 1)
  expect_equal(-d9$eff, c(-3.1130, -2.7889, -2.5133, -2.0120), tolerance = 5e-4)
  expect_equal(-d9$fut, c(-0.3916, -0.7827, -1.2002, -2.0120), tolerance = 5e-4)
  expect_equal(d9$info_ratio, 1.2456, tolerance = 5e-4)

  # Example 10: error-spending Pocock futility-only bounds.
  d10 <- manual_es_design(t, eff_kind = NULL, fut_kind = "pocock",
                          alpha = 0.025, power = 0.8, two_sided = FALSE,
                          binding = FALSE)
  expect_equal(d10$info_ratio, 1.3060, tolerance = 5e-4)
  expect_equal(d10$fut, c(-0.1307, 0.5751, 1.1163, 1.5672, 1.9600), tolerance = 5e-4)
  expect_equal(d10$eff[5], qnorm(0.975), tolerance = 1e-6)
  expect_equal(manual_z_pvalue(d10$fut, "upper"),
               c(0.5520, 0.2826, 0.1321, 0.0585, 0.0250),
               tolerance = 5e-4)
})
