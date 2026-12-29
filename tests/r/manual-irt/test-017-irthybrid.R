# Stata 19 Item Response Theory Reference Manual — irt hybrid
# https://www.stata.com/manuals/irtirthybrid.pdf
#
# Example 1: science.dta — irt hybrid (nrm q1-q3) (pcm q4)
# Example 2: masc1.dta — irt 3pl q1-q9, sepguessing startvalues(iterate(5))
#   and irt hybrid (2pl q2 q3 q5 q8 q9) (3pl q1 q4 q6 q7, sepg), startval(iter(5))

test_that("IRT manual 017 irt hybrid: example 1 NRM + PCM matches manual", {
  res <- run_manual_example(
    c(
      'use "science.dta", clear',
      "irt hybrid (nrm q1-q3) (pcm q4)",
      'display "E_N=" %16.12g e(N)',
      'display "E_LL=" %16.12g e(ll)',
      'display "E_IRT_K_EQ=" %16.12g e(irt_k_eq)',
      'display "E_MODEL1=" e(model1)',
      'display "E_MODEL2=" e(model2)'
    ),
    data = "science"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Hybrid IRT model\\s+Number of obs\\s*=\\s*1,799")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-9168\\.2854")
  expect_manual_num_approx(res, "E_N", 1799, tol = 0)
  expect_manual_num_approx(res, "E_LL", -9168.2854, tol = 5e-3)
  expect_manual_num_approx(res, "E_IRT_K_EQ", 2, tol = 0)
  expect_equal(manual_tag(res, "E_MODEL1"), "nrm")
  expect_equal(manual_tag(res, "E_MODEL2"), "pcm")

  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(0.4646853, 0.1344318, 3.46, 0.001), tol = 4e-3, label = "q1:a2")
  expect_manual_row_approx(res, "^\\s*3 vs 1\\s+", c(-0.7170683, 0.1835435, -3.91, 0.000), tol = 5e-3, label = "q1:a3")
  expect_manual_row_approx(res, "^\\s*4 vs 1\\s+", c(-0.5973805, 0.1601828, -3.73, 0.000), tol = 5e-3, label = "q1:a4")
  expect_manual_row_approx(res, "^\\s*Discrim\\s+", c(0.3300808, 0.0526185, 6.27, 0.000), tol = 3e-3, label = "q4:a")
  expect_manual_row_approx(res, "^\\s*2 vs 1\\s+", c(-2.056822, 0.322035, -6.39, 0.000), tol = 8e-3, label = "q4:b1")
  expect_manual_row_approx(res, "^\\s*3 vs 2\\s+", c(-0.2976236, 0.1923535, -1.55, 0.122), tol = 5e-3, label = "q4:b2")
  expect_manual_row_approx(res, "^\\s*4 vs 3\\s+", c(0.8472731, 0.2048051, 4.14, 0.000), tol = 5e-3, label = "q4:b3")
})

test_that("IRT manual 017 irt hybrid: example 2 sepguessing and 2PL+3PL hybrid", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 3pl q1-q9, sepguessing startvalues(iterate(5))",
      'display "LL_SEPG=" %16.12g e(ll)',
      'display "SEPG1=" %16.12g e(sepguess1)',
      'display "HYB_BEGIN"',
      "irt hybrid (2pl q2 q3 q5 q8 q9) (3pl q1 q4 q6 q7, sepg), startval(iter(5))",
      'display "LL_HYB=" %16.12g e(ll)',
      'display "HYB_MODEL1=" e(model1)',
      'display "HYB_MODEL2=" e(model2)',
      'display "HYB_SEPG2=" %16.12g e(sepguess2)'
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL_SEPG", -4113.6933, tol = 5e-3)
  expect_manual_num_approx(res, "SEPG1", 1, tol = 0)
  expect_manual_num_approx(res, "LL_HYB", -4113.6933, tol = 5e-3)
  expect_equal(manual_tag(res, "HYB_MODEL1"), "2pl")
  expect_equal(manual_tag(res, "HYB_MODEL2"), "3pl")
  expect_manual_num_approx(res, "HYB_SEPG2", 1, tol = 0)

  hyb <- manual_section(res, "HYB_BEGIN")
  expect_manual_output_match(hyb, "Hybrid IRT model\\s+Number of obs\\s*=\\s*800")
  expect_manual_row_approx(hyb, "^\\s*Discrim\\s+", c(0.6595289, 0.1141777, 5.78, 0.000), tol = 5e-3, label = "q2:a")
  expect_manual_row_approx(hyb, "^\\s*Diff\\s+", c(-1.664009, 0.1868519, -8.91, 0.000), tol = 8e-3, label = "q8:b")
  expect_manual_row_approx(hyb, "^\\s*Guess\\s+", c(0.1725445, 0.0485985, 0.0772932, 0.2677957), tol = 8e-3, label = "q6:c")
})
