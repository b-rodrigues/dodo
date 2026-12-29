# Stata 19 Bayesian Model Averaging Reference Manual — bmastats pip
# https://www.stata.com/manuals/bmabmastatspip.pdf
#
# Example: PIPs with factor-variable interactions
#   use auto, clear
#   order make price foreign rep78
#   bmaregress price i.foreign##i.rep78 mpg-gear_ratio, rseed(18)
#   bmastats pip
#   bmastats pip, inputorder all
#   bmastats pip, cutoff(0.5)
#   bmastats pip i.rep78

test_that("BMA manual 012 bmastats pip: PIP summaries and options match manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "order make price foreign rep78",
      "bmaregress price i.foreign##i.rep78 mpg-gear_ratio, rseed(18)",
      "bmastats pip",
      'display "P_N=" %16.12g r(N)',
      'display "P_P=" %16.12g r(p)',
      'display "P_PMPTYPE=" r(pmptype)',
      "return list",
      'display "PIP_INPUTORDER_BEGIN"',
      "bmastats pip, inputorder all",
      'display "PIP_CUTOFF_BEGIN"',
      "bmastats pip, cutoff(0.5)",
      'display "PIP_REP78_BEGIN"',
      "bmastats pip i.rep78",
      'display "P3_VARNAMES=" r(varnames)'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging\\s+No\\. of obs\\s+=\\s+69")
  expect_manual_output_match(res, "No\\. of predictors\\s+=\\s+16")
  expect_manual_output_match(res, "MC3 sampling\\s+Groups\\s+=\\s+16")
  expect_manual_output_match(res, "Heredity: Strong")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+105")
  expect_manual_output_match(res, "For CPMP >= \\.9 =\\s+14")
  expect_manual_output_match(res, "Mean model size\\s+=\\s+2\\.625")
  expect_manual_output_match(res, "Acceptance rate\\s+=\\s+0\\.2686")
  expect_manual_output_match(res, "g: Benchmark, g = 256")
  expect_manual_output_match(res, "Shrinkage, g/\\(1\\+g\\) = 0\\.9961")
  expect_manual_output_match(res, "Mean sigma2\\s+=\\s+4\\.239e\\+06")
  expect_manual_output_match(res, "Sampling correlation = 0\\.9962")

  # Default bmastats pip output.
  expect_manual_output_match(res, "Posterior inclusion probability \\(PIP\\)")
  expect_manual_output_match(res, "No\\. of obs\\s+=\\s+69")
  expect_manual_output_match(res, "No\\. of predictors\\s+=\\s+16")
  expect_manual_output_match(res, "Groups\\s+=\\s+16")
  expect_manual_output_match(res, "Always\\s+=\\s+0")
  expect_manual_output_match(res, "Reported\\s+=\\s+12")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+105")
  expect_manual_output_match(res, "Mean model size\\s+=\\s+2\\.625")
  expect_manual_output_match(res, "Foreign\\s+\\.99846\\s+1")
  expect_manual_output_match(res, "weight\\s+\\.78147\\s+12")
  expect_manual_output_match(res, "length\\s+\\.35377\\s+13")
  expect_manual_output_match(res, "displacement\\s+\\.27357\\s+15")
  expect_manual_output_match(res, "headroom\\s+\\.0575\\s+10")
  expect_manual_output_match(res, "turn\\s+\\.037379\\s+14")
  expect_manual_output_match(res, "gear_ratio\\s+\\.031843\\s+16")
  expect_manual_output_match(res, "5\\s+\\.020152\\s+5")
  expect_manual_output_match(res, "trunk\\s+\\.018163\\s+11")
  expect_manual_output_match(res, "4\\s+\\.015373\\s+4")
  expect_manual_output_match(res, "3\\s+\\.013669\\s+3")
  expect_manual_output_match(res, "2\\s+\\.013639\\s+2")
  expect_manual_output_match(res, "_cons\\s+1\\s+0")
  expect_manual_output_match(res, "Note: Using analytical PMPs\\.")
  expect_manual_output_match(res, "4 predictors with PIP less than")

  expect_equal(manual_num(res, "P_N"), 69)
  expect_equal(manual_num(res, "P_P"), 16)
  expect_equal(manual_tag(res, "P_PMPTYPE"), "analytical")
  expect_manual_output_match(res, "r\\(p_groups\\)\\s*=\\s*16")
  expect_manual_output_match(res, "r\\(p_always\\)\\s*=\\s*0")
  expect_manual_output_match(res, "r\\(p_rpt\\)\\s*=\\s*12")
  expect_manual_output_match(res, "r\\(k_models\\)\\s*=\\s*105")
  expect_manual_output_match(res, "r\\(msize_mean\\)\\s*=\\s*2\\.625")
  expect_manual_output_match(res, "r\\(summary\\)\\s*:")

  # inputorder all.
  inputorder <- manual_section(res, "PIP_INPUTORDER_BEGIN", "PIP_CUTOFF_BEGIN")
  expect_manual_output_match(inputorder, "Reported\\s+=\\s+16")
  expect_manual_output_match(inputorder, "Foreign\\s+\\.99846\\s+1")
  expect_manual_output_match(inputorder, "Foreign#3\\s+0\\s+6")
  expect_manual_output_match(inputorder, "Foreign#4\\s+\\.0002665\\s+7")
  expect_manual_output_match(inputorder, "Foreign#5\\s+0\\s+8")
  expect_manual_output_match(inputorder, "mpg\\s+\\.0094456\\s+9")
  expect_manual_output_match(inputorder, "2\\s+\\.013639\\s+2")
  expect_manual_output_match(inputorder, "5\\s+\\.020152\\s+5")

  # cutoff(0.5).
  cutoff <- manual_section(res, "PIP_CUTOFF_BEGIN", "PIP_REP78_BEGIN")
  expect_manual_output_match(cutoff, "Reported\\s+=\\s+2")
  expect_manual_output_match(cutoff, "Foreign\\s+\\.99846\\s+1")
  expect_manual_output_match(cutoff, "weight\\s+\\.78147\\s+12")
  expect_manual_output_match(cutoff, "Note: 14 predictors with PIP less than")

  # bmastats pip i.rep78.
  rep78 <- manual_section(res, "PIP_REP78_BEGIN")
  expect_manual_output_match(rep78, "Reported\\s+=\\s+4")
  expect_manual_output_match(rep78, "5\\s+\\.020152\\s+5")
  expect_manual_output_match(rep78, "4\\s+\\.015373\\s+4")
  expect_manual_output_match(rep78, "3\\s+\\.013669\\s+3")
  expect_manual_output_match(rep78, "2\\s+\\.013639\\s+2")
  expect_false(any(grepl("weight|Foreign\\b", rep78$lines, perl = TRUE)),
               info = "bmastats pip i.rep78 reported predictors outside rep78")
  expect_true(manual_tag(res, "P3_VARNAMES") %in% c("rep78", "i.rep78"),
              info = paste("r(varnames) mismatch:", manual_tag(res, "P3_VARNAMES")))
})
