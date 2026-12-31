# Stata 19 Meta-Analysis Reference Manual — meta (Overview workflow)
# https://www.stata.com/manuals/metameta.pdf
#
# Full end-to-end tour covering Examples 1-17: meta set, meta summarize,
# meta forestplot (standard, subgroup, cumulative), meta esize (binary),
# meta galbraithplot, meta regress, estat bubbleplot, meta funnelplot (basic &
# contour-enhanced), meta bias (harbord), meta trimfill (funnel), meta mvregress,
# meta meregress, meta multilevel, and meta psycorr (with credinterval).

test_that("meta manual 001: end-to-end workflow across all major meta commands", {
  res <- run_manual_example(
    c(
      'use "pupiliq.dta", clear',
      'meta set stdmdiff se, studylabel(studylbl) eslabel("Std. mean diff.")',
      'display "EX2_SUM"',
      "meta summarize",
      "meta forestplot",
      'graph export "m_ex3_fp.svg", replace',
      'display "EX4_SUB"',
      "meta summarize, subgroup(week1)",
      "meta forestplot, subgroup(week1)",
      'graph export "m_ex4_sub.svg", replace',
      'use "strepto.dta", clear',
      "meta esize ndeadt nsurvt ndeadc nsurvc, studylabel(studyplus) common",
      "meta forestplot, cumulative(year) or crop(0.5 .)",
      'graph export "m_ex6_cum.svg", replace',
      'display "EX6_SUM"',
      "meta summarize, cumulative(year) or",
      'use "bcg.dta", clear',
      "meta esize npost nnegt nposc nnegc, esize(lnrratio) studylabel(studylbl)",
      "meta galbraithplot",
      'graph export "m_ex8_gal.svg", replace',
      'display "EX9_REG"',
      "summarize latitude, meanonly",
      "generate double latitude_c = latitude - r(mean)",
      "meta regress latitude_c",
      "estat bubbleplot",
      'graph export "m_ex10_bub.svg", replace',
      'use "nsaids.dta", clear',
      "meta esize nstreat-nfcontrol",
      "meta funnelplot",
      'graph export "m_ex11_fun.svg", replace',
      "meta funnelplot, contours(1 5 10)",
      'graph export "m_ex12_cfun.svg", replace',
      'display "EX13_BIAS"',
      "meta bias, harbord",
      'display "EX14_TRIM"',
      "meta trimfill, eform funnel(contours(1 5 10))",
      'graph export "m_ex14_trim.svg", replace',
      'use "periodontal.dta", clear',
      'display "EX15_MV"',
      "meta mvregress y1 y2 = pubyear, wcovvariables(v11 v12 v22)",
      'use "schoolcal.dta", clear',
      'display "EX16_ME"',
      "meta multilevel stdmdiff, relevels(district school) essevariable(se)",
      'use "mapsycorr_uvirr.dta", clear',
      "meta psycorr rho n, xreliability(rxxr) yreliability(ryyr) xuratios(ux)",
      'display "EX17_PSY"',
      "meta summarize, credinterval"
    ),
    data = c("pupiliq", "strepto", "bcg", "nsaids", "periodontal", "schoolcal", "mapsycorr_uvirr")
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(manual_section(res, "EX2_SUM", "EX4_SUB"), "Number of studies\\s+=\\s+19")
  expect_manual_output_match(manual_section(res, "EX4_SUB", "EX6_SUM"), "Q_b = chi2\\(1\\)")
  expect_manual_output_match(manual_section(res, "EX6_SUM", "EX9_REG"), "Cumulative meta-analysis summary")
  expect_manual_output_match(manual_section(res, "EX9_REG", "EX13_BIAS"), "latitude_c")
  expect_manual_output_match(manual_section(res, "EX13_BIAS", "EX14_TRIM"), "Harbord")
  expect_manual_output_match(manual_section(res, "EX14_TRIM", "EX15_MV"), "trim-and-fill")
  expect_manual_output_match(manual_section(res, "EX15_MV", "EX16_ME"), "Log restricted-likelihood\\s+=\\s+-3\\.5399")
  expect_manual_output_match(manual_section(res, "EX16_ME", "EX17_PSY"), "Log restricted-likelihood\\s+=\\s+-7\\.9587")
  expect_manual_output_match(manual_section(res, "EX17_PSY"), "credibility interval")

  for (fn in c("m_ex3_fp.svg", "m_ex4_sub.svg", "m_ex6_cum.svg", "m_ex8_gal.svg",
               "m_ex10_bub.svg", "m_ex11_fun.svg", "m_ex12_cfun.svg", "m_ex14_trim.svg")) {
    expect_manual_plot_saved(res, fn)
  }
})
