# Stata 19 Meta-Analysis Reference Manual — meta esize
# https://www.stata.com/manuals/metametaesize.pdf
#
# Examples 1-12: two-group binary (lnoratio, lnrratio, zerocells, common(mhaenszel)),
# two-group continuous (hedgesg, mdiff, dlaird, fixed), single proportion
# (ftukeyprop, logitprop, dlaird, common), and correlation (fisherz, correlation,
# dlaird, common).

test_that("meta esize examples 1-4: two-group binary outcomes and zero-cell adjustments", {
  res <- run_manual_example(
    c(
      'use "metaesbin.dta", clear',
      'display "EX1_SET"',
      "meta esize tdead tsurv cdead csurv",
      'display "EX1_SUM"',
      "meta summarize",
      'display "EX2_SET"',
      "meta esize tdead tsurv cdead csurv, esize(lnrratio)",
      'display "EX3A_SET"',
      "meta esize tdead tsurv cdead csurv, zerocells(.003)",
      'display "EX3B_SET"',
      "meta esize tdead tsurv cdead csurv, zerocells(tacc)",
      'display "EX4_SET"',
      "meta esize tdead tsurv cdead csurv, common(mhaenszel)"
    ),
    data = "metaesbin"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1 <- manual_section(res, "EX1_SET", "EX1_SUM")
  expect_manual_output_match(e1, "No\\. of studies:\\s+4")
  expect_manual_output_match(e1, "Type:\\s+lnoratio")
  expect_manual_output_match(e1, "Label:\\s+Log odds-ratio")
  expect_manual_output_match(e1, "Zero-cells adj\\.:\\s+0\\.5,\\s*only0")
  expect_manual_output_match(e1, "Model:\\s+Random effects")
  expect_manual_output_match(e1, "Method:\\s+REML")

  s1 <- manual_section(res, "EX1_SUM", "EX2_SET")
  expect_manual_output_match(s1, "tau2\\s+=\\s+1\\.4417")
  expect_manual_output_match(s1, "I2 \\(%\\)\\s+=\\s+69\\.33")
  expect_manual_output_match(s1, "H2\\s+=\\s+3\\.26")
  expect_manual_row_approx(s1, "^\\s*Study 1\\s+", c(-0.600, -2.079, 0.879, 27.80), tol = 1e-2)
  expect_manual_row_approx(s1, "^\\s*Study 2\\s+", c(0.351, -2.510, 3.212, 15.65), tol = 1e-2)
  expect_manual_row_approx(s1, "^\\s*Study 3\\s+", c(0.778, -0.031, 1.586, 34.69), tol = 1e-2)
  expect_manual_row_approx(s1, "^\\s*Study 4\\s+", c(-2.567, -4.638, -0.495, 21.85), tol = 1e-2)
  expect_manual_row_approx(s1, "^\\s*theta\\s+", c(-0.403, -1.869, 1.063), tol = 2e-3)
  expect_manual_output_match(s1, "Test of theta = 0:\\s+z =\\s+-0\\.54\\s+Prob > \\|z\\| =\\s+0\\.5899")
  expect_manual_output_match(s1, "Test of homogeneity:\\s+Q = chi2\\(3\\) =\\s+9\\.93\\s+Prob > Q =\\s+0\\.0192")

  e2 <- manual_section(res, "EX2_SET", "EX3A_SET")
  expect_manual_output_match(e2, "Type:\\s+lnrratio")
  expect_manual_output_match(e2, "Label:\\s+Log risk-ratio")
  expect_manual_output_match(e2, "Zero-cells adj\\.:\\s+0\\.5,\\s*only0")

  e3a <- manual_section(res, "EX3A_SET", "EX3B_SET")
  expect_manual_output_match(e3a, "Zero-cells adj\\.:\\s+\\.003,\\s*only0")

  e3b <- manual_section(res, "EX3B_SET", "EX4_SET")
  expect_manual_output_match(e3b, "Zero-cells adj\\.:\\s+tacc")

  e4 <- manual_section(res, "EX4_SET")
  expect_manual_output_match(e4, "Model:\\s+Common effect")
  expect_manual_output_match(e4, "Method:\\s+Mantel-Haenszel")
})

test_that("meta esize examples 5-7: two-group continuous outcomes", {
  res <- run_manual_example(
    c(
      'use "metaescnt.dta", clear',
      'display "EX5"',
      "meta esize n1 m1 sd1 n2 m2 sd2",
      'display "EX6"',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(mdiff)",
      'display "EX7A"',
      "meta esize n1 m1 sd1 n2 m2 sd2, random(dlaird)",
      'display "EX7B"',
      "meta esize n1 m1 sd1 n2 m2 sd2, fixed",
      'display "EX_EXACT"',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(hedgesg, exact)",
      'display "EX_COHEN"',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(cohend, holkinse)",
      'display "EX_GLASS"',
      "meta esize n1 m1 sd1 n2 m2 sd2, esize(glassdelta2)"
    ),
    data = "metaescnt"
  )

  expect_identical(res$status, 0L, info = res$output)

  e5 <- manual_section(res, "EX5", "EX6")
  expect_manual_output_match(e5, "No\\. of studies:\\s+10")
  expect_manual_output_match(e5, "Type:\\s+hedgesg")
  expect_manual_output_match(e5, "Label:\\s+Hedges's g")
  expect_manual_output_match(e5, "Bias correction:\\s+Approximate")
  expect_manual_output_match(e5, "Std\\. err\\. adj\\.:\\s+None")

  e6 <- manual_section(res, "EX6", "EX7A")
  expect_manual_output_match(e6, "Type:\\s+mdiff")
  expect_manual_output_match(e6, "Label:\\s+Mean diff\\.")

  e7a <- manual_section(res, "EX7A", "EX7B")
  expect_manual_output_match(e7a, "Method:\\s+DerSimonian-Laird")

  e7b <- manual_section(res, "EX7B", "EX_EXACT")
  expect_manual_output_match(e7b, "Model:\\s+Fixed effects")
  expect_manual_output_match(e7b, "Method:\\s+Inverse-variance")

  ex <- manual_section(res, "EX_EXACT", "EX_COHEN")
  expect_manual_output_match(ex, "Bias correction:\\s+Exact")

  ch <- manual_section(res, "EX_COHEN", "EX_GLASS")
  expect_manual_output_match(ch, "Type:\\s+cohend")
  expect_manual_output_match(ch, "Std\\. err\\. adj\\.:\\s+Hedges-Olkin")

  gl <- manual_section(res, "EX_GLASS")
  expect_manual_output_match(gl, "Type:\\s+glassdelta2")
})

test_that("meta esize examples 8-10: single proportion outcomes", {
  res <- run_manual_example(
    c(
      'use "metaesprop.dta", clear',
      'display "EX8"',
      "meta esize nsucc ssize",
      'display "EX9"',
      "meta esize nsucc ssize, esize(logitprop)",
      'display "EX10A"',
      "meta esize nsucc ssize, random(dlaird)",
      'display "EX10B"',
      "meta esize nsucc ssize, common"
    ),
    data = "metaesprop"
  )

  expect_identical(res$status, 0L, info = res$output)

  e8 <- manual_section(res, "EX8", "EX9")
  expect_manual_output_match(e8, "No\\. of studies:\\s+6")
  expect_manual_output_match(e8, "Type:\\s+ftukeyprop")
  expect_manual_output_match(e8, "Label:\\s+Freeman-Tukey's p")

  e9 <- manual_section(res, "EX9", "EX10A")
  expect_manual_output_match(e9, "Type:\\s+logitprop")
  expect_manual_output_match(e9, "Label:\\s+Logit proportion")
  expect_manual_output_match(e9, "Zero-cells adj\\.:\\s+None; no zero cells")

  e10a <- manual_section(res, "EX10A", "EX10B")
  expect_manual_output_match(e10a, "Method:\\s+DerSimonian-Laird")

  e10b <- manual_section(res, "EX10B")
  expect_manual_output_match(e10b, "Model:\\s+Common effect")
  expect_manual_output_match(e10b, "Method:\\s+Inverse-variance")
})

test_that("meta esize examples 11-12: correlation data", {
  res <- run_manual_example(
    c(
      'use "metaescorr.dta", clear',
      'display "EX11A"',
      "meta esize rho n, fisherz",
      'display "EX11B"',
      "meta esize rho n, correlation",
      'display "EX12A"',
      "meta esize rho n, fisherz random(dlaird)",
      'display "EX12B"',
      "meta esize rho n, fisherz common"
    ),
    data = "metaescorr"
  )

  expect_identical(res$status, 0L, info = res$output)

  e11a <- manual_section(res, "EX11A", "EX11B")
  expect_manual_output_match(e11a, "No\\. of studies:\\s+7")
  expect_manual_output_match(e11a, "Type:\\s+fisherz")
  expect_manual_output_match(e11a, "Label:\\s+Fisher's z")

  e11b <- manual_section(res, "EX11B", "EX12A")
  expect_manual_output_match(e11b, "Type:\\s+correlation")
  expect_manual_output_match(e11b, "Label:\\s+Correlation")

  e12a <- manual_section(res, "EX12A", "EX12B")
  expect_manual_output_match(e12a, "Method:\\s+DerSimonian-Laird")

  e12b <- manual_section(res, "EX12B")
  expect_manual_output_match(e12b, "Model:\\s+Common effect")
  expect_manual_output_match(e12b, "Method:\\s+Inverse-variance")
})
