# Stata 19 Multilevel Mixed-Effects Reference Manual — mepoisson postestimation
# https://www.stata.com/manuals/memepoissonpostestimation.pdf
#
# Worked example:
# - Example 1: Predicting counts and random effects (epilepsy.dta)

test_that("ME manual 025 mepoisson postestimation: Example 1 epilepsy.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "epilepsy.dta", clear',
      'mepoisson seizures treat lbas lbas_trt lage visit || subject: visit, cov(unstructured) intpoints(9)',
      'predict re_visit re_cons, reffects',
      'generate b1 = _b[visit] + re_visit',
      'generate b0 = _b[_cons] + re_cons',
      'by subject, sort: generate tolist = _n==1',
      'display "BS_BEGIN"',
      'list subject treat b1 b0 if tolist & (subject <=5 | subject >=55)',
      'count if tolist & treat',
      'display "N_TRT=" r(N)',
      'count if tolist & treat & b1 < 0',
      'display "N_TRT_NEG=" r(N)',
      'count if tolist & !treat',
      'display "N_PLC=" r(N)',
      'count if tolist & !treat & b1 < 0',
      'display "N_PLC_NEG=" r(N)',
      'predict n',
      'display "N_BEGIN"',
      'list subject treat visit seizures n if subject <= 2 | subject >= 58, sep(0)'
    ),
    data = "epilepsy"
  )

  expect_identical(res$status, 0L, info = res$output)

  bs <- manual_section(res, "BS_BEGIN", "N_BEGIN")
  expect_manual_row_approx(bs, "^\\s*1\\.\\s+1\\s+Placebo\\s+", c(-0.428854, 2.13539), tol = 5e-3, label = "s1")
  expect_manual_row_approx(bs, "^\\s*17\\.\\s+5\\s+Placebo\\s+", c(0.6082718, 2.110739), tol = 5e-3, label = "s5")
  expect_manual_row_approx(bs, "^\\s*217\\.\\s+55\\s+Progabide\\s+", c(-0.2308834, 2.282539), tol = 5e-3, label = "s55")
  expect_manual_row_approx(bs, "^\\s*233\\.\\s+59\\s+Progabide\\s+", c(-0.1269573, 2.171541), tol = 5e-3, label = "s59")
  expect_equal(manual_num(bs, "N_TRT"), 31)
  expect_equal(manual_num(bs, "N_TRT_NEG"), 25)
  expect_equal(manual_num(bs, "N_PLC"), 28)
  expect_equal(manual_num(bs, "N_PLC_NEG"), 20)

  n <- manual_section(res, "N_BEGIN")
  expect_manual_row_approx(n, "^\\s*1\\.\\s+1\\s+Placebo\\s+", c(-0.3, 5, 3.775774), tol = 1e-2, label = "n1")
  expect_manual_row_approx(n, "^\\s*229\\.\\s+58\\s+Progabide\\s+", c(-0.3, 0, 0.9611137), tol = 1e-2, label = "n229")
  expect_manual_row_approx(n, "^\\s*236\\.\\s+59\\s+Progabide\\s+", c(0.3, 2, 2.230013), tol = 1e-2, label = "n236")
})
