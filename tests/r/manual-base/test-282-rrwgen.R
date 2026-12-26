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
  # Approx: rwgen replicate frequency weights depend on Stata's proprietary RNG stream;
  # verify sum(freq_1)==74 above, valid integer counts, and close bootstrap/fweight estimates.
  expect_manual_output_match(res, "^\\s*1\\.\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "^\\s*10\\.\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+\\s+[0-9]+")
  expect_manual_output_match(res, "^74$")
  expect_manual_row_approx(res, "Wald\\s+chi2\\(2\\)\\s*=\\s*", c(50.08), rel_tol = 0.35, label = "rwgen wald")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.320737, 0.493339, 6.73, 0.000), rel_tol = 0.25, tol = 0.05, label = "rwgen weight")
  expect_manual_row_approx(res, "^\\s*(Foreign|1\\.foreign)\\s+", c(3637.001, 584.5176, 6.22, 0.000), rel_tol = 0.30, tol = 0.05, label = "rwgen foreign")
  expect_manual_row_approx(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*", c(42.81), rel_tol = 0.35, label = "rwgen F")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.377376, 0.3677504, 9.18, 0.000), rel_tol = 0.35, tol = 0.05, label = "rwgen fw weight")
})
