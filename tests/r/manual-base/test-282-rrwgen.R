# Stata 19 Base Reference Manual — rwgen
# https://www.stata.com/manuals/rrwgen.pdf
#
#   use "auto.dta", clear
#   rwgen bsample freq_, reps(100) rseed(20)
#   list freq_1-freq_5 in 1/10
#   quietly summarize freq_1
#   display r(sum)
#   bootstrap, fweights(freq_1-freq_100): regress price weight i.foreign
#   regress price weight i.foreign [fweight=freq_1]

test_that("rwgen: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rwgen bsample freq_, reps(100) rseed(20)",
      "list freq_1-freq_5 in 1/10",
      "quietly summarize freq_1",
      "display r(sum)",
      "bootstrap, fweights(freq_1-freq_100): regress price weight i.foreign",
      "regress price weight i.foreign [fweight=freq_1]"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+2\\s+0\\s+1\\s+0\\s+0")
  expect_manual_output_match(res, "10\\.\\s+2\\s+0\\s+2\\s+1\\s+0")
  expect_manual_output_match(res, "^74$")
  expect_manual_output_match(res, "Wald\\s+chi2\\(2\\)\\s*=\\s*50\\.08")
  expect_manual_output_match(res, "weight\\s+3\\.320737\\s+\\.493339\\s+6\\.73\\s+0\\.000\\s+2\\.35381\\s+4\\.287663")
  expect_manual_output_match(res, "Foreign\\s+3637\\.001\\s+584\\.5176\\s+6\\.22\\s+0\\.000\\s+2491\\.368\\s+4782\\.635")
  expect_manual_output_match(res, "F\\(2,\\s*71\\)\\s*=\\s*42\\.81")
  expect_manual_output_match(res, "weight\\s+3\\.377376\\s+\\.3677504\\s+9\\.18\\s+0\\.000")
})
