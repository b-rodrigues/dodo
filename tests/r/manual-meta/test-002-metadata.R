# Stata 19 Meta-Analysis Reference Manual — meta data
# https://www.stata.com/manuals/metametadata.pdf
#
# Examples 1-6: precomputed log hazard ratios (meta set), continuous outcomes
# (meta esize), binary outcomes (meta esize), single proportion (meta esize),
# correlation data (meta esize), and meta query / meta update.

test_that("meta data example 1: precomputed log hazard-ratios using meta set", {
  res <- run_manual_example(
    c(
      'use "leukemia2.dta", clear',
      'display "SET1"',
      "meta set loghr seloghr",
      "describe _meta*",
      "list _meta*",
      'display "SUM1"',
      "meta summarize",
      'generate studylbl = author + " (" + string(year) + ")"',
      'display "SET2"',
      'meta set loghr seloghr, studylabel(studylbl) eslabel("Ln(HR)")',
      'display "SUM2"',
      "meta summarize, noheader"
    ),
    data = "leukemia2"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "SET1", "SUM1")
  expect_manual_output_match(s1, "No\\. of studies:\\s+4")
  expect_manual_output_match(s1, "Study label:\\s+Generic")
  expect_manual_output_match(s1, "Study size:\\s+N/A")
  expect_manual_output_match(s1, "Type:\\s+<generic>")
  expect_manual_output_match(s1, "Variable:\\s+loghr")
  expect_manual_output_match(s1, "Std\\. err\\.:\\s+seloghr")
  expect_manual_row_approx(s1, "^\\s*1\\.\\s+1\\s+Study 1\\s+", c(-0.592, 0.345, -1.2681876, 0.08418756), tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*2\\.\\s+2\\s+Study 2\\s+", c(-0.0791, 0.0787, -0.23334916, 0.07514916), tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*3\\.\\s+3\\s+Study 3\\s+", c(-0.237, 0.144, -0.51923481, 0.0452348), tol = 1e-4)
  expect_manual_row_approx(s1, "^\\s*4\\.\\s+4\\s+Study 4\\s+", c(0.163, 0.312, -0.44850877, 0.77450878), tol = 1e-4)

  sum1 <- manual_section(res, "SUM1", "SET2")
  expect_manual_output_match(sum1, "tau2\\s+=\\s+0\\.0000")
  expect_manual_output_match(sum1, "I2 \\(%\\)\\s+=\\s+0\\.00")
  expect_manual_output_match(sum1, "H2\\s+=\\s+1\\.00")
  expect_manual_row_approx(sum1, "^\\s*Study 2\\s+", c(-0.079, -0.233, 0.075, 70.70), tol = 1e-2)
  expect_manual_row_approx(sum1, "^\\s*theta\\s+", c(-0.120, -0.250, 0.009), tol = 1e-3)
  expect_manual_output_match(sum1, "Test of theta = 0:\\s+z =\\s+-1\\.82\\s+Prob > \\|z\\| =\\s+0\\.0688")
  expect_manual_output_match(sum1, "Test of homogeneity:\\s+Q = chi2\\(3\\) =\\s+3\\.62\\s+Prob > Q =\\s+0\\.3049")

  set2 <- manual_section(res, "SET2", "SUM2")
  expect_manual_output_match(set2, "Study label:\\s+studylbl")
  expect_manual_output_match(set2, "Label:\\s+Ln\\(HR\\)")

  sum2 <- manual_section(res, "SUM2")
  expect_manual_output_match(sum2, "Johnson et al\\. \\(1996\\)")
  expect_manual_output_match(sum2, "Leporrier \\(2001\\)")
  expect_manual_output_match(sum2, "Rai \\(2000\\)")
  expect_manual_output_match(sum2, "Robak \\(2000\\)")
  expect_manual_row_approx(sum2, "^\\s*theta\\s+", c(-0.120, -0.250, 0.009), tol = 1e-3)
})

test_that("meta data examples 2-5: meta esize for continuous, binary, proportion, correlation", {
  res <- run_manual_example(
    c(
      'use "asthma.dta", clear',
      'display "EX2A"',
      "meta esize ni meani sdi nc meanc sdc",
      'display "EX2B"',
      "meta esize ni meani sdi nc meanc sdc, esize(hedgesg, holkinse)",
      'display "EX2C"',
      "meta esize ni meani sdi nc meanc sdc, esize(mdiff)",
      'use "bcg.dta", clear',
      'display "EX3A"',
      "meta esize npost nnegt nposc nnegc",
      'display "EX3B"',
      "meta esize npost nnegt nposc nnegc, esize(lnrratio) studylabel(studylbl)",
      'use "miller1978.dta", clear',
      'display "EX4A"',
      "meta esize ndeaths pensize",
      'display "EX4B"',
      "meta esize ndeaths pensize, esize(proportion)",
      'use "adherence.dta", clear',
      'display "EX5A"',
      "meta esize rho n, fisherz",
      'display "EX5B"',
      "meta esize rho n, correlation"
    ),
    data = c("asthma", "bcg", "miller1978", "adherence")
  )

  expect_identical(res$status, 0L, info = res$output)

  e2a <- manual_section(res, "EX2A", "EX2B")
  expect_manual_output_match(e2a, "\\(2 missing values generated\\)")
  expect_manual_output_match(e2a, "No\\. of studies:\\s+13")
  expect_manual_output_match(e2a, "Type:\\s+hedgesg")
  expect_manual_output_match(e2a, "Bias correction:\\s+Approximate")

  e2b <- manual_section(res, "EX2B", "EX2C")
  expect_manual_output_match(e2b, "Std\\. err\\. adj\\.:\\s+Hedges-Olkin")

  e2c <- manual_section(res, "EX2C", "EX3A")
  expect_manual_output_match(e2c, "Type:\\s+mdiff")
  expect_manual_output_match(e2c, "Label:\\s+Mean diff\\.")

  e3a <- manual_section(res, "EX3A", "EX3B")
  expect_manual_output_match(e3a, "Zero-cells adj\\.:\\s+None; no zero cells")
  expect_manual_output_match(e3a, "Type:\\s+lnoratio")

  e3b <- manual_section(res, "EX3B", "EX4A")
  expect_manual_output_match(e3b, "Type:\\s+lnrratio")
  expect_manual_output_match(e3b, "Study label:\\s+studylbl")

  e4a <- manual_section(res, "EX4A", "EX4B")
  expect_manual_output_match(e4a, "No\\. of studies:\\s+4")
  expect_manual_output_match(e4a, "Type:\\s+ftukeyprop")

  e4b <- manual_section(res, "EX4B", "EX5A")
  expect_manual_output_match(e4b, "Type:\\s+proportion")
  expect_manual_output_match(e4b, "Zero-cells adj\\.:\\s+None; no zero cells")

  e5a <- manual_section(res, "EX5A", "EX5B")
  expect_manual_output_match(e5a, "No\\. of studies:\\s+16")
  expect_manual_output_match(e5a, "Type:\\s+fisherz")

  e5b <- manual_section(res, "EX5B")
  expect_manual_output_match(e5b, "Type:\\s+correlation")
})

test_that("meta data example 6: meta query and meta update", {
  res <- run_manual_example(
    c(
      'use "bcg.dta", clear',
      'display "Q_NONE"',
      "meta query",
      "quietly meta esize npost nnegt nposc nnegc",
      'display "Q_AFTER"',
      "meta query",
      'display "U_BCG"',
      "meta update, esize(lnrratio) studylabel(studylbl)",
      'use "leukemia2.dta", clear',
      "quietly meta set loghr seloghr",
      "generate ssize = ntreat + ncontrol",
      'display "U_LEU"',
      "meta update, studysize(ssize)"
    ),
    data = c("bcg", "leukemia2")
  )

  expect_identical(res$status, 0L, info = res$output)

  qn <- manual_section(res, "Q_NONE", "Q_AFTER")
  expect_manual_output_match(qn, "data not meta set")

  qa <- manual_section(res, "Q_AFTER", "U_BCG")
  expect_manual_output_match(qa, "-> meta esize npost nnegt nposc nnegc")
  expect_manual_output_match(qa, "Type:\\s+lnoratio")

  ub <- manual_section(res, "U_BCG", "U_LEU")
  expect_manual_output_match(ub, "-> meta esize npost nnegt nposc nnegc")
  expect_manual_output_match(ub, "Type:\\s+lnrratio")
  expect_manual_output_match(ub, "Study label:\\s+studylbl")

  ul <- manual_section(res, "U_LEU")
  expect_manual_output_match(ul, "-> meta set loghr seloghr")
  expect_manual_output_match(ul, "Study size:\\s+ssize")
})
