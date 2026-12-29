# Stata 19 Item Response Theory Reference Manual — DIF
# https://www.stata.com/manuals/irtdif.pdf
#
# Overview entry cross-checking uniform and nonuniform DIF detection across
# difmh, diflogistic, and multiple-group irt on masc2.dta.

test_that("IRT manual 028 DIF: difmh, diflogistic, and group IRT agree on q4", {
  res <- run_manual_example(
    c(
      'use "masc2.dta", clear',
      "difmh q1-q9, group(female)",
      'display "MH_P_Q4=" %16.12g r(dif)[4,2]',
      'display "MH_OR_Q4=" %16.12g r(dif)[4,3]',
      "diflogistic q1-q9, group(female)",
      'display "LOG_NU_P_Q4=" %16.12g r(dif)[4,2]',
      "irt 2pl q1-q5, group(female)",
      "estimates store nodif",
      "irt (0: 2pl q4) (1: 2pl q4) (2pl q1 q2 q3 q5), group(female)",
      "lrtest nodif .",
      'display "IRT_P_Q4=" %16.12g r(p)'
    ),
    data = "masc2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(manual_num(res, "MH_P_Q4") < 0.05)
  expect_true(manual_num(res, "MH_OR_Q4") < 1.0)
  expect_true(manual_num(res, "LOG_NU_P_Q4") < 0.01)
  expect_true(manual_num(res, "IRT_P_Q4") < 0.01)
})
