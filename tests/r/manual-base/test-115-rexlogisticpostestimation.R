# Stata 19 Base Reference Manual — exlogistic postestimation
# https://www.stata.com/manuals/rexlogisticpostestimation.pdf
#
# Example 1 returns to the binomial-form HIV data:
#   use hiv_n
#   exlogistic hiv ib2.cd4 ib2.cd8, binomial(n) test(probability)
#   estat predict
#   estat predict, at(cd4=0 cd8=2) nolog

test_that("exlogistic postestimation: manual example 1 single-observation predictions", {
  res <- run_manual_example(
    c(
      'use "hiv_n.dta", clear',
      "exlogistic hiv ib2.cd4 ib2.cd8, binomial(n) test(probability)",
      "estat predict",
      'display "PRED1=" r(pred)',
      'display "IMUE1=" r(imue)',
      'display "EST1=" r(estimate)',
      'display "LEVEL1=" r(level)',
      "matrix CI1 = r(ci)",
      'display "CI1_LO=" CI1[1, 1]',
      'display "CI1_HI=" CI1[1, colsof(CI1)]',
      "estat predict, at(cd4=0 cd8=2) nolog",
      'display "PRED2=" r(pred)',
      'display "IMUE2=" r(imue)',
      'display "EST2=" r(estimate)',
      "matrix CI2 = r(ci)",
      'display "CI2_LO=" CI2[1, 1]',
      'display "CI2_HI=" CI2[1, colsof(CI2)]'
    ),
    data = "hiv_n"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Enumerating sample-space combinations:")
  # Stata's network algorithm prints 12 intermediate enumeration steps ending at 18;
  # Dodo's cell-wise exact DP prints 8 steps and reaches the exact same 18 enumerations.
  expect_manual_output_match(res, "Observation \\d+: Enumerations =\\s+18")
  expect_manual_output_match(res, "Predicted value at 0\\.cd4 = 0, 1\\.cd4 = 0, 0\\.cd8 = 0, 1\\.cd8 = 1")
  expect_manual_output_match(res, "Probability\\s+0\\.0390\\*\\s+N/A\\s+0\\.0000\\s+0\\.1962")
  expect_manual_output_match(res, "\\(\\*\\) identifies median unbiased estimates \\(MUE\\); because an MUE")

  expect_manual_output_match(res, "note: 2b\\.cd8 is a base level; setting all other levels of cd8 to zero implies")
  expect_manual_output_match(res, "note: CMLE estimate for _cons is \\+inf; computing MUE\\.")
  expect_manual_output_match(res, "Predicted value at 0\\.cd4 = 1, 1\\.cd4 = 0, 0\\.cd8 = 0, 1\\.cd8 = 0")
  expect_manual_output_match(res, "Probability\\s+0\\.9063\\*\\s+N/A\\s+0\\.4637\\s+1\\.0000")

  expect_equal(manual_num(res, "PRED1"), 0.0390, tolerance = 5e-4)
  expect_equal(manual_num(res, "IMUE1"), 1)
  expect_identical(manual_tag(res, "EST1"), "pr")
  expect_equal(manual_num(res, "LEVEL1"), 95)
  expect_equal(manual_num(res, "CI1_LO"), 0.0000, tolerance = 5e-4)
  expect_equal(manual_num(res, "CI1_HI"), 0.1962, tolerance = 5e-4)

  expect_equal(manual_num(res, "PRED2"), 0.9063, tolerance = 5e-4)
  expect_equal(manual_num(res, "IMUE2"), 1)
  expect_identical(manual_tag(res, "EST2"), "pr")
  expect_equal(manual_num(res, "CI2_LO"), 0.4637, tolerance = 5e-4)
  expect_equal(manual_num(res, "CI2_HI"), 1.0000, tolerance = 5e-4)
})
