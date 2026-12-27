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
    sprintf('display "%s_ALPHA=" r(alpha)', prefix),
    sprintf('display "%s_BETA=" r(beta)', prefix),
    sprintf('display "%s_POWER=" r(power)', prefix),
    sprintf('display "%s_NLOOKS=" r(nlooks)', prefix),
    sprintf('display "%s_STOP=" r(stop)', prefix),
    sprintf('display "%s_ONESIDED=" r(onesided)', prefix),
    sprintf('display "%s_BINDING=" r(binding)', prefix),
    sprintf('display "%s_DIRECTION=" r(direction)', prefix),
    sprintf('display "%s_EFFBND=" r(effbnd)', prefix),
    sprintf('display "%s_INFO_RATIO=" r(info_ratio)', prefix),
    sprintf('display "%s_Z_FIXED=" r(z_fixed)', prefix)
  )
}

test_that("gsbounds: example 1 two-sided Pocock efficacy bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, efficacy(pocock) nlooks(5)", "E1"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Pocock")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2286")
  expect_manual_output_match(res, "Fixed-study crit\\. values\\s*=\\s*.*1\\.9600")
  for (look in 1:5) {
    frac <- c("0\\.20", "0\\.40", "0\\.60", "0\\.80", "1\\.00")[look]
    expect_manual_output_match(
      res,
      paste0("^\\s*", look, "\\s+", frac,
             "\\s+-2\\.4132\\s+2\\.4132\\s+0\\.0158")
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
})

test_that("gsbounds: example 2 two-sided O'Brien-Fleming efficacy bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, efficacy(obfleming) nlooks(5) graphbounds", "E2"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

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
    r <- rows[[look]]
    expect_manual_output_match(res, paste0(
      "^\\s*", look, "\\s+", gsub("\\.", "\\\\.", r[1]),
      "\\s+", gsub("\\.", "\\\\.", r[2]),
      "\\s+", gsub("\\.", "\\\\.", r[3]),
      "\\s+", gsub("\\.", "\\\\.", r[4])
    ))
  }
  expect_identical(manual_tag(res, "E2_EFFBND"), "obfleming")
  expect_equal(manual_num(res, "E2_INFO_RATIO"), 1.0284, tolerance = 5e-4)
  expect_equal(manual_num(res, "E2_NLOOKS"), 5)
})

test_that("gsbounds: example 3 two-sided Wang-Tsiatis efficacy bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, efficacy(wtsiatis(0.25)) nlooks(5) graphbounds", "E3"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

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
    r <- rows[[look]]
    expect_manual_output_match(res, paste0(
      "^\\s*", look, "\\s+", gsub("\\.", "\\\\.", r[1]),
      "\\s+", gsub("\\.", "\\\\.", r[2]),
      "\\s+", gsub("\\.", "\\\\.", r[3]),
      "\\s+", gsub("\\.", "\\\\.", r[4])
    ))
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
    'display "E4_EFFPARAM=" r(effparam)',
    'display "E4_FUTPARAM=" r(futparam)',
    'display "E4_FUTBND=" r(futbnd)'
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Efficacy:\\s*Wang.*Tsiatis.*0\\.2500")
  expect_manual_output_match(res, "Futility:\\s*O.*Brien.*Fleming,\\s*binding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.1961")
  expect_manual_output_match(res, "^\\s*1\\s+0\\.20\\s+-3\\.0960\\s+3\\.0960\\s+0\\.0020\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "^\\s*2\\s+0\\.40\\s+-2\\.6034\\s+2\\.6034\\s+0\\.0092\\s+-0\\.3669\\s+0\\.3669\\s+0\\.7137")
  expect_manual_output_match(res, "^\\s*3\\s+0\\.60\\s+-2\\.3525\\s+2\\.3525\\s+0\\.0186\\s+-1\\.0907\\s+1\\.0907\\s+0\\.2754")
  expect_manual_output_match(res, "^\\s*4\\s+0\\.80\\s+-2\\.1892\\s+2\\.1892\\s+0\\.0286\\s+-1\\.6297\\s+1\\.6297\\s+0\\.1032")
  expect_manual_output_match(res, "^\\s*5\\s+1\\.00\\s+-2\\.0704\\s+2\\.0704\\s+0\\.0384\\s+-2\\.0704\\s+2\\.0704\\s+0\\.0384")

  expect_equal(manual_num(res, "E4_STOP"), 2)
  expect_equal(manual_num(res, "E4_BINDING"), 1)
  expect_identical(manual_tag(res, "E4_EFFBND"), "wtsiatis")
  expect_identical(manual_tag(res, "E4_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "E4_EFFPARAM"), 0.25, tolerance = 1e-8)
  expect_equal(manual_num(res, "E4_INFO_RATIO"), 1.1961, tolerance = 5e-4)
  expect_equal(manual_num(res, "E4_NLOOKS"), 5)
  expect_identical(manual_tag(res, "E4_DIRECTION"), "two-sided")
})

test_that("gsbounds: example 5 nonbinding futility leaves efficacy bounds unchanged", {
  res <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, efficacy(wtsiatis(0.25)) futility(obfleming) nlooks(5)",
      "E5"
    ),
    'display "E5_FUTBND=" r(futbnd)'
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*O.*Brien.*Fleming,\\s*nonbinding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2507")
  # Efficacy bounds match example 3 (nonbinding futility does not change them).
  expect_manual_output_match(res, "^\\s*1\\s+0\\.20\\s+-3\\.1941\\s+3\\.1941\\s+0\\.0014\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_output_match(res, "^\\s*2\\s+0\\.40\\s+-2\\.6859\\s+2\\.6859\\s+0\\.0072\\s+-0\\.4050\\s+0\\.4050\\s+0\\.6855")
  expect_manual_output_match(res, "^\\s*3\\s+0\\.60\\s+-2\\.4270\\s+2\\.4270\\s+0\\.0152\\s+-1\\.1396\\s+1\\.1396\\s+0\\.2544")
  expect_manual_output_match(res, "^\\s*4\\s+0\\.80\\s+-2\\.2586\\s+2\\.2586\\s+0\\.0239\\s+-1\\.6875\\s+1\\.6875\\s+0\\.0915")
  expect_manual_output_match(res, "^\\s*5\\s+1\\.00\\s+-2\\.1360\\s+2\\.1360\\s+0\\.0327\\s+-2\\.1360\\s+2\\.1360\\s+0\\.0327")

  expect_equal(manual_num(res, "E5_STOP"), 2)
  expect_equal(manual_num(res, "E5_BINDING"), 0)
  expect_identical(manual_tag(res, "E5_FUTBND"), "obfleming")
  expect_equal(manual_num(res, "E5_INFO_RATIO"), 1.2507, tolerance = 5e-4)
})

gsbounds_aspent_tags <- function(prefix, matrix_name = "aspent", nlooks = 5L) {
  vapply(seq_len(nlooks), function(k) {
    sprintf('display "%s_A%d=" %%12.8g el(r(%s),%d,1)', prefix, k, matrix_name, k)
  }, character(1))
}

test_that("gsbounds: example 6 one-sided O'Brien-Fleming efficacy bounds", {
  res <- run_manual_example(gsbounds_display(
    "gsbounds, alpha(0.025) efficacy(obfleming) nlooks(5) upper graphbounds",
    "E6"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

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
    r <- rows[[look]]
    expect_manual_output_match(res, paste0(
      "^\\s*", look, "\\s+", gsub("\\.", "\\\\.", r[1]),
      "\\s+", gsub("\\.", "\\\\.", r[2]),
      "\\s+", gsub("\\.", "\\\\.", r[3])
    ))
  }
  expect_equal(manual_num(res, "E6_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E6_BETA"), 0.2)
  expect_equal(manual_num(res, "E6_ONESIDED"), 1)
  expect_identical(manual_tag(res, "E6_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E6_Z_FIXED"), 1.959964, tolerance = 5e-4)
  expect_equal(manual_num(res, "E6_INFO_RATIO"), 1.0284, tolerance = 5e-4)
})

test_that("gsbounds: example 7 classical and error-spending O'Brien-Fleming r(aspent)", {
  res <- run_manual_example(c(
    "gsbounds, alpha(0.025) efficacy(obfleming) nlooks(5) upper",
    "matrix list r(aspent)",
    gsbounds_aspent_tags("CLASSIC"),
    gsbounds_display(
      "gsbounds, alpha(0.025) efficacy(errobfleming) nlooks(5) upper graphbounds",
      "ERR"
    ),
    "matrix list r(aspent)",
    gsbounds_aspent_tags("ESPEND")
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "r\\(aspent\\)\\[5,1\\]")
  expect_manual_output_match(res, "Look 1\\s+2\\.537e-06")
  expect_manual_output_match(res, "Look 2\\s+\\.00062953")
  expect_manual_output_match(res, "Look 3\\s+\\.0044518")
  expect_manual_output_match(res, "Look 4\\s+\\.01279229")
  expect_manual_output_match(res, "Look 5\\s+\\.025")

  expect_manual_output_match(res, "Efficacy:\\s*Error-spending O.*Brien.*Fleming style")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.0247")
  expect_manual_output_match(res, "^\\s*1\\s+0\\.20\\s+4\\.8769\\s+0\\.0000")
  expect_manual_output_match(res, "^\\s*2\\s+0\\.40\\s+3\\.3570\\s+0\\.0004")
  expect_manual_output_match(res, "^\\s*3\\s+0\\.60\\s+2\\.6803\\s+0\\.0037")
  expect_manual_output_match(res, "^\\s*4\\s+0\\.80\\s+2\\.2898\\s+0\\.0110")
  expect_manual_output_match(res, "^\\s*5\\s+1\\.00\\s+2\\.0310\\s+0\\.0211")
  expect_manual_output_match(res, "Look 1\\s+5\\.389e-07")
  expect_manual_output_match(res, "Look 2\\s+\\.00039415")
  expect_manual_output_match(res, "Look 3\\s+\\.00380806")
  expect_manual_output_match(res, "Look 4\\s+\\.01221179")
  expect_manual_output_match(res, "Look 5\\s+\\.025")

  expect_equal(manual_num(res, "CLASSIC_A1"), 2.537e-06, tolerance = 2e-8)
  expect_equal(manual_num(res, "CLASSIC_A2"), 0.00062953, tolerance = 5e-8)
  expect_equal(manual_num(res, "CLASSIC_A3"), 0.0044518, tolerance = 5e-7)
  expect_equal(manual_num(res, "CLASSIC_A4"), 0.01279229, tolerance = 5e-7)
  expect_equal(manual_num(res, "CLASSIC_A5"), 0.025, tolerance = 1e-8)
  expect_equal(manual_num(res, "ESPEND_A1"), 5.389e-07, tolerance = 2e-9)
  expect_equal(manual_num(res, "ESPEND_A2"), 0.00039415, tolerance = 5e-8)
  expect_equal(manual_num(res, "ESPEND_A3"), 0.00380806, tolerance = 5e-7)
  expect_equal(manual_num(res, "ESPEND_A4"), 0.01221179, tolerance = 5e-7)
  expect_equal(manual_num(res, "ESPEND_A5"), 0.025, tolerance = 1e-8)
  expect_identical(manual_tag(res, "ERR_EFFBND"), "errobfleming")
  expect_equal(manual_num(res, "ERR_INFO_RATIO"), 1.0247, tolerance = 5e-4)
})

test_that("gsbounds: example 8 one-sided lower error-spending efficacy and futility", {
  res <- run_manual_example(c(
    gsbounds_display(
      "gsbounds, alpha(0.025) power(0.9) efficacy(kdemets(3)) futility(hsdecani(1)) nlooks(3) lower graphbounds",
      "E8"
    ),
    'display "E8_EFFPARAM=" r(effparam)',
    'display "E8_FUTPARAM=" r(futparam)',
    'display "E8_FUTBND=" r(futbnd)'
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "alpha\\s*=\\s*0\\.0250\\s+\\(lower one-sided\\)")
  expect_manual_output_match(res, "Efficacy:\\s*Error-spending Kim.*DeMets,\\s*rho = 3\\.0000")
  expect_manual_output_match(res, "Futility:\\s*Error-spending Hwang.*Shih.*de Cani,\\s*nonbinding,\\s*gamma = 1\\.0000")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2315")
  expect_manual_output_match(res, "Fixed-study crit\\. value\\s*=\\s*-1\\.9600")
  expect_manual_output_match(res, "^\\s*1\\s+0\\.33\\s+-3\\.1130\\s+0\\.0009\\s+-0\\.3798\\s+0\\.3521")
  expect_manual_output_match(res, "^\\s*2\\s+0\\.67\\s+-2\\.4619\\s+0\\.0069\\s+-1\\.3016\\s+0\\.0965")
  expect_manual_output_match(res, "^\\s*3\\s+1\\.00\\s+-2\\.0087\\s+0\\.0223\\s+-2\\.0087\\s+0\\.0223")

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
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.2456")
  expect_manual_output_match(res, "^\\s*1\\s+0\\.33\\s+-3\\.1130\\s+0\\.0009\\s+-0\\.3916\\s+0\\.3477")
  expect_manual_output_match(res, "^\\s*2\\s+0\\.50\\s+-2\\.7889\\s+0\\.0026\\s+-0\\.7827\\s+0\\.2169")
  expect_manual_output_match(res, "^\\s*3\\s+0\\.67\\s+-2\\.5133\\s+0\\.0060\\s+-1\\.2002\\s+0\\.1150")
  expect_manual_output_match(res, "^\\s*4\\s+1\\.00\\s+-2\\.0120\\s+0\\.0221\\s+-2\\.0120\\s+0\\.0221")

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
    'display "E10_FUTBND=" r(futbnd)'
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Futility:\\s*Error-spending Pocock style,\\s*nonbinding")
  expect_manual_output_match(res, "Info\\. ratio\\s*=\\s*1\\.3060")
  expect_manual_output_match(res, "^\\s*1\\s+0\\.20\\s+-0\\.1307\\s+0\\.5520")
  expect_manual_output_match(res, "^\\s*2\\s+0\\.40\\s+0\\.5751\\s+0\\.2826")
  expect_manual_output_match(res, "^\\s*3\\s+0\\.60\\s+1\\.1163\\s+0\\.1321")
  expect_manual_output_match(res, "^\\s*4\\s+0\\.80\\s+1\\.5672\\s+0\\.0585")
  expect_manual_output_match(res, "^\\s*5\\s+1\\.00\\s+1\\.9600\\s+0\\.0250\\s+1\\.9600\\s+0\\.0250")

  expect_equal(manual_num(res, "E10_STOP"), 0)
  expect_equal(manual_num(res, "E10_BINDING"), 0)
  expect_equal(manual_num(res, "E10_NLOOKS"), 5)
  expect_identical(manual_tag(res, "E10_DIRECTION"), "upper")
  expect_equal(manual_num(res, "E10_ONESIDED"), 1)
  expect_equal(manual_num(res, "E10_ALPHA"), 0.025)
  expect_equal(manual_num(res, "E10_POWER"), 0.8)
  expect_equal(manual_num(res, "E10_INFO_RATIO"), 1.3060, tolerance = 5e-4)
  expect_identical(manual_tag(res, "E10_FUTBND"), "errpocock")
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

test_that("gsbounds oracle: binding and nonbinding classical futility formula and error control", {
  t <- (1:5) / 5
  F <- (qnorm(0.975) + qnorm(0.8))^2

  # Example 4: binding Wang-Tsiatis efficacy + O'Brien-Fleming futility.
  C4 <- 2.0704
  M4 <- F * 1.1961
  eff4 <- C4 * t^(0.25 - 0.5)
  fut4 <- manual_classical_futility(t, C4, M4, 0)
  expect_equal(eff4, c(3.0960, 2.6034, 2.3525, 2.1892, 2.0704), tolerance = 1e-3)
  expect_true(fut4[1] < 0)                       # futility bound invalid at look 1
  expect_equal(fut4[-1], c(0.3669, 1.0907, 1.6297, 2.0704), tolerance = 2e-3)
  f4 <- c(0, fut4[-1])
  a4 <- manual_gs_probs(t, -eff4, eff4, -f4, f4, mu = 0, ignore_futility = FALSE)
  b4 <- manual_gs_probs(t, -eff4, eff4, -f4, f4, mu = sqrt(M4), ignore_futility = FALSE)
  expect_equal(a4$total_eff, 0.05, tolerance = 1e-3)
  expect_equal(b4$total_fut, 0.20, tolerance = 1e-3)

  # Example 5: nonbinding futility keeps the example 3 efficacy bounds.
  wt <- manual_classical_efficacy(t, 0.25, 0.05, 0.8, two_sided = TRUE)
  C5 <- wt$C
  M5 <- F * 1.2507
  fut5 <- manual_classical_futility(t, C5, M5, 0)
  expect_true(fut5[1] < 0)
  expect_equal(fut5[-1], c(0.4050, 1.1396, 1.6875, 2.1360), tolerance = 2e-3)
  f5 <- c(0, fut5[-1])
  a5 <- manual_gs_probs(t, -wt$bounds, wt$bounds, -f5, f5,
                        mu = 0, ignore_futility = TRUE)
  b5 <- manual_gs_probs(t, -wt$bounds, wt$bounds, -f5, f5,
                        mu = sqrt(M5), ignore_futility = FALSE)
  expect_equal(a5$total_eff, 0.05, tolerance = 1e-3)
  expect_equal(b5$total_fut, 0.20, tolerance = 1e-3)
})

test_that("gsbounds oracle: error-spending functions match r(aspent) and printed bounds", {
  t <- (1:5) / 5

  # Example 7: classical vs error-spending O'Brien-Fleming one-sided alpha 0.025.
  classic_b <- c(4.5617, 3.2256, 2.6337, 2.2809, 2.0401)
  pc <- manual_gs_probs(t, rep(-Inf, 5), classic_b, ignore_futility = TRUE, mu = 0)
  expect_equal(cumsum(pc$eff),
               c(2.537e-06, 0.00062953, 0.0044518, 0.01279229, 0.025),
               tolerance = 2e-5, scale = 1)

  spent <- manual_alpha_spent("obfleming", t, 0.025, two_sided = FALSE)
  expect_equal(spent,
               c(5.389e-07, 0.00039415, 0.00380806, 0.01221179, 0.025),
               tolerance = 1e-7)
  err_b <- c(4.8769, 3.3570, 2.6803, 2.2898, 2.0310)
  pe <- manual_gs_probs(t, rep(-Inf, 5), err_b, ignore_futility = TRUE, mu = 0)
  expect_equal(cumsum(pe$eff), spent, tolerance = 1e-4)
  F <- (qnorm(1 - 0.025) + qnorm(0.8))^2
  M <- uniroot(function(M) {
    manual_gs_probs(t, rep(-Inf, 5), err_b, ignore_futility = TRUE,
                    mu = sqrt(M))$total_eff - 0.8
  }, c(F * 0.8, F * 1.5))$root
  expect_equal(M / F, 1.0247, tolerance = 5e-4)

  # Example 8: Kim-DeMets efficacy and Hwang-Shih-de-Cani nonbinding futility.
  t3 <- (1:3) / 3
  eff8 <- c(3.1130, 2.4619, 2.0087)
  fut8 <- c(-0.3798, -1.3016, -2.0087)
  p8a <- manual_gs_probs(t3, eff_lo = -eff8, eff_hi = rep(Inf, 3),
                         ignore_futility = TRUE, mu = 0)
  expect_equal(cumsum(p8a$eff),
               manual_alpha_spent("kdemets", t3, 0.025, FALSE, rho = 3),
               tolerance = 2e-5)
  F8 <- (qnorm(1 - 0.025) + qnorm(0.9))^2
  M8 <- F8 * 1.2315
  p8b <- manual_gs_probs(t3, eff_lo = -eff8, eff_hi = rep(Inf, 3),
                         fut_lo = fut8, fut_hi = rep(Inf, 3),
                         mu = -sqrt(M8), ignore_futility = FALSE)
  expect_equal(cumsum(p8b$fut),
               manual_alpha_spent("hsdecani", t3, 0.1, FALSE, gamma = 1),
               tolerance = 5e-4)
  expect_equal(p8b$total_eff, 0.9, tolerance = 1e-3)

  # Example 10: error-spending Pocock futility-only bounds.
  fut10 <- c(-0.1307, 0.5751, 1.1163, 1.5672, 1.9600)
  eff10 <- c(Inf, Inf, Inf, Inf, 1.9600)
  p10a <- manual_gs_probs(t, rep(-Inf, 5), eff10, ignore_futility = TRUE, mu = 0)
  expect_equal(p10a$total_eff, 0.025, tolerance = 1e-4)
  M10 <- F * 1.3060
  p10b <- manual_gs_probs(t, rep(-Inf, 5), eff10,
                          rep(-Inf, 5), fut10,
                          mu = sqrt(M10), ignore_futility = FALSE)
  expect_equal(cumsum(p10b$fut),
               manual_alpha_spent("pocock", t, 0.2, FALSE),
               tolerance = 5e-4)
  expect_equal(manual_z_pvalue(fut10, "upper"),
               c(0.5520, 0.2826, 0.1321, 0.0585, 0.0250),
               tolerance = 5e-4)
})
