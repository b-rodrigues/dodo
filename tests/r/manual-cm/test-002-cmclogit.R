# Stata 19 Choice Models Reference Manual — cmclogit
# https://www.stata.com/manuals/cmcmclogit.pdf

test_that("CM manual 002 cmclogit: example 1 car choice, replay or noheader, and margins", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "list consumerid car purchase dealers gender income if consumerid <= 4, sepby(consumerid) abbr(10)",
      "cmset consumerid car",
      "cmchoiceset",
      'display "EX1_FIT"',
      "cmclogit purchase dealers, casevars(i.gender income)",
      'display "E_CMD=" e(cmd)',
      'display "E_N=" e(N)',
      'display "E_N_CASE=" e(N_case)',
      'display "E_K_ALT=" e(k_alt)',
      'display "E_K_IND=" e(k_indvars)',
      'display "E_K_CASE=" e(k_casevars)',
      'display "E_I_BASE=" e(i_base)',
      'display "E_ALT_MIN=" e(alt_min)',
      'display "E_ALT_MAX=" e(alt_max)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)',
      'display "E_DF_M=" e(df_m)',
      'display "E_P=" %16.10f e(p)',
      'display "EX1_REPLAY"',
      "cmclogit, or noheader",
      'display "EX1_MARGINS"',
      "margins, at(dealers=generate(dealers)) at(dealers=generate(dealers+1)) contrast(atcontrast(r)) alternative(European)"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  sf <- manual_section(res, "EX1_FIT", "EX1_REPLAY")
  expect_manual_output_match(sf, "Conditional logit choice model")
  expect_manual_output_match(sf, "Number of obs\\s*=\\s*3,075")
  expect_manual_output_match(sf, "Number of cases\\s*=\\s*862")
  expect_manual_output_match(sf, "Wald chi2\\(7\\)\\s*=\\s*51\\.03")
  expect_manual_output_match(sf, "Log likelihood\\s*=\\s*-948\\.12096")
  expect_manual_output_match(sf, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(sf, "^\\s*dealers\\s+", c(0.0448082, 0.0262818, 1.70, 0.088, -0.0067032, 0.0963196), tol = 1e-4)
  expect_manual_output_match(sf, "American\\s+\\(base alternative\\)")
  expect_manual_row_approx(sf, "^\\s*Male\\s+", c(-0.379326, 0.1712399, -2.22, 0.027, -0.71495, -0.0437021), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*income\\s+", c(0.0154978, 0.0065145, 2.38, 0.017, 0.0027296, 0.0282659), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*_cons\\s+", c(-0.4787261, 0.331378, -1.44, 0.149, -1.128215, 0.1707628), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*Male\\s+", c(0.653345, 0.2647694, 2.47, 0.014, 0.1344065, 1.172283), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*income\\s+", c(0.0343647, 0.0080286, 4.28, 0.000, 0.0186289, 0.0501006), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*_cons\\s+", c(-2.839606, 0.461613, -6.15, 0.000, -3.744351, -1.934861), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*Male\\s+", c(0.0679233, 0.4464535, 0.15, 0.879, -0.8071094, 0.942956), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*income\\s+", c(-0.0377716, 0.0158434, -2.38, 0.017, -0.068824, -0.0067191), tol = 1e-4)
  expect_manual_row_approx(sf, "^\\s*_cons\\s+", c(0.0511728, 0.8033048, 0.06, 0.949, -1.523276, 1.625621), tol = 1e-4)

  expect_equal(manual_tag(sf, "E_CMD"), "cmclogit")
  expect_equal(manual_num(sf, "E_N"), 3075)
  expect_equal(manual_num(sf, "E_N_CASE"), 862)
  expect_equal(manual_num(sf, "E_K_ALT"), 4)
  expect_equal(manual_num(sf, "E_K_IND"), 1)
  expect_equal(manual_num(sf, "E_K_CASE"), 2)
  expect_equal(manual_num(sf, "E_I_BASE"), 1)
  expect_equal(manual_num(sf, "E_ALT_MIN"), 3)
  expect_equal(manual_num(sf, "E_ALT_MAX"), 4)
  expect_manual_num_approx(sf, "E_LL", -948.12096, tol = 1e-4)
  expect_manual_num_approx(sf, "E_CHI2", 51.03, tol = 0.02)
  expect_equal(manual_num(sf, "E_DF_M"), 7)

  sr <- manual_section(res, "EX1_REPLAY", "EX1_MARGINS")
  expect_false(any(grepl("Number of obs", sr$lines)), info = "noheader replay printed header")
  expect_manual_output_match(sr, "Odds ratio")
  expect_manual_row_approx(sr, "^\\s*dealers\\s+", c(1.045827, 0.0274862, 1.70, 0.088, 0.9933192, 1.101111), tol = 1e-4)
  expect_manual_row_approx(sr, "^\\s*Male\\s+", c(0.6843225, 0.1171833, -2.22, 0.027, 0.4892166, 0.9572391), tol = 1e-4)
  expect_manual_row_approx(sr, "^\\s*Male\\s+", c(1.921959, 0.5088759, 2.47, 0.014, 1.143858, 3.229358), tol = 1e-4)
  expect_manual_row_approx(sr, "^\\s*Male\\s+", c(1.070283, 0.4778316, 0.15, 0.879, 0.4461458, 2.56756), tol = 1e-4)
  expect_manual_output_match(sr, "Note: Exponentiated coefficients represent odds ratios")

  sm <- manual_section(res, "EX1_MARGINS")
  expect_manual_output_match(sm, "Contrasts of predictive margins")
  expect_manual_output_match(sm, "Alternative:\\s+European")
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+American\\s+", c(1, 2.81, 0.0937), tol = 0.02)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+Japanese\\s+", c(1, 2.80, 0.0940), tol = 0.02)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+European\\s+", c(1, 2.82, 0.0934), tol = 0.02)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+Korean\\s+", c(1, 2.52, 0.1121), tol = 0.02)
  expect_manual_row_approx(sm, "Joint\\s+", c(3, 2.84, 0.4177), tol = 0.02)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+American\\s+", c(-0.0028946, 0.0017268, -0.0062791, 0.0004899), tol = 1e-4)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+Japanese\\s+", c(-0.0024619, 0.0014701, -0.0053434, 0.0004195), tol = 1e-4)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+European\\s+", c(0.0056244, 0.0033521, -0.0009456, 0.0121944), tol = 1e-4)
  expect_manual_row_approx(sm, "\\(2 vs 1\\)\\s+Korean\\s+", c(-0.0002679, 0.0001686, -0.0005983, 0.0000625), tol = 1e-4)
})

test_that("CM manual 002 cmclogit: examples 2-3 basealternative and altwise", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      'display "EX2_BASE"',
      "cmclogit purchase dealers, casevars(i.gender income) basealternative(Japanese) or",
      'display "EX3_ALTWISE"',
      "cmclogit purchase dealers, casevars(i.gender income) altwise or basealternative(American)",
      'display "EX3_CS"',
      "cmchoiceset if e(sample) == 1"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s2 <- manual_section(res, "EX2_BASE", "EX3_ALTWISE")
  expect_manual_output_match(s2, "Log likelihood\\s*=\\s*-948\\.12096")
  expect_manual_output_match(s2, "Japanese\\s+\\(base alternative\\)")
  expect_manual_row_approx(s2, "^\\s*dealers\\s+", c(1.045827, 0.0274862, 1.70, 0.088, 0.9933192, 1.101111), tol = 1e-4)
  expect_manual_row_approx(s2, "^\\s*Male\\s+", c(1.461299, 0.2502327, 2.22, 0.027, 1.044671, 2.044084), tol = 1e-4)
  expect_manual_row_approx(s2, "^\\s*Male\\s+", c(2.808557, 0.7404989, 3.92, 0.000, 1.675163, 4.708792), tol = 1e-4)
  expect_manual_row_approx(s2, "^\\s*Male\\s+", c(1.564004, 0.698962, 1.00, 0.317, 0.6513754, 3.755299), tol = 1e-4)

  s3 <- manual_section(res, "EX3_ALTWISE", "EX3_CS")
  expect_manual_output_match(s3, "Number of obs\\s*=\\s*3,137")
  expect_manual_output_match(s3, "Number of cases\\s*=\\s*885")
  expect_manual_output_match(s3, "Wald chi2\\(7\\)\\s*=\\s*54\\.18")
  expect_manual_output_match(s3, "Log likelihood\\s*=\\s*-965\\.0164")
  expect_manual_row_approx(s3, "^\\s*dealers\\s+", c(1.05095, 0.0272151, 1.92, 0.055, 0.9989405, 1.105668), tol = 1e-4)
  expect_manual_row_approx(s3, "^\\s*Male\\s+", c(0.6866621, 0.1165921, -2.21, 0.027, 0.4922809, 0.9577963), tol = 1e-4)
  expect_manual_row_approx(s3, "^\\s*Male\\s+", c(1.997394, 0.5266466, 2.62, 0.009, 1.191324, 3.348863), tol = 1e-4)
  expect_manual_row_approx(s3, "^\\s*income\\s+", c(0.9628352, 0.0153454, -2.38, 0.017, 0.9332236, 0.9933864), tol = 1e-4)

  scs <- manual_section(res, "EX3_CS")
  expect_manual_row_approx(scs, "^\\s*1 2\\s+", c(2, 0.23, 0.23), tol = 0.01)
  expect_manual_row_approx(scs, "^\\s*1 2 3\\s+", c(378, 42.71, 42.94), tol = 0.01)
  expect_manual_row_approx(scs, "^\\s*1 2 3 4\\s+", c(489, 55.25, 98.19), tol = 0.01)
  expect_manual_row_approx(scs, "^\\s*Total\\s+", c(885, 100.00), tol = 0.01)
})

test_that("CM manual 002 cmclogit: example 4 panel data defaults to vce(cluster)", {
  res <- run_manual_example(
    c(
      'use "carchoice_panel.dta", clear',
      "list consumerid carnumber car purchase if inlist(consumerid, 6, 7), sepby(consumerid carnumber) abbr(10)",
      "cmset consumerid carnumber car",
      'display "EX4_FIT"',
      "cmclogit purchase dealers, casevars(i.gender income) or basealternative(American)",
      'display "E_VCE=" e(vce)',
      'display "E_CLUSTVAR=" e(clustvar)',
      'display "E_N_CLUST=" e(N_clust)',
      'display "E_LL=" %16.10f e(ll)',
      'display "E_CHI2=" %16.10f e(chi2)'
    ),
    data = "carchoice_panel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s4 <- manual_section(res, "EX4_FIT")
  expect_manual_output_match(s4, "default vcetype for panel data is")
  expect_manual_output_match(s4, "vce\\(cluster consumerid\\)")
  expect_manual_output_match(s4, "Number of obs\\s*=\\s*3,728")
  expect_manual_output_match(s4, "Number of cases\\s*=\\s*1045|Number of cases\\s*=\\s*1,045")
  expect_manual_output_match(s4, "Wald chi2\\(7\\)\\s*=\\s*42\\.76")
  expect_manual_output_match(s4, "Log pseudolikelihood\\s*=\\s*-1220\\.8604")
  expect_manual_output_match(s4, "862 clusters in consumerid")
  expect_manual_row_approx(s4, "^\\s*dealers\\s+", c(1.020878, 0.0236626, 0.89, 0.373, 0.9755374, 1.068325), tol = 1e-3)
  expect_manual_row_approx(s4, "^\\s*Male\\s+", c(0.6751564, 0.1104886, -2.40, 0.016, 0.4898986, 0.9304704), tol = 1e-3)
  expect_manual_row_approx(s4, "^\\s*Male\\s+", c(1.590534, 0.3411024, 2.16, 0.030, 1.044711, 2.421529), tol = 1e-3)
  expect_manual_row_approx(s4, "^\\s*Male\\s+", c(1.133754, 0.3022134, 0.47, 0.638, 0.6723919, 1.911679), tol = 1e-3)
  expect_equal(manual_tag(s4, "E_VCE"), "cluster")
  expect_equal(manual_tag(s4, "E_CLUSTVAR"), "consumerid")
  expect_equal(manual_num(s4, "E_N_CLUST"), 862)
  expect_manual_num_approx(s4, "E_LL", -1220.8604, tol = 1e-3)
  expect_manual_num_approx(s4, "E_CHI2", 42.76, tol = 0.05)
})
