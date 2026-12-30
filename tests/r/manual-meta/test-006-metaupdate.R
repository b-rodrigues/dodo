# Stata 19 Meta-Analysis Reference Manual — meta update
# https://www.stata.com/manuals/metametaupdate.pdf
#
# Tests meta query [, short], meta update (after meta esize and meta set),
# and meta clear preserving original data while removing _meta_* vars/chars.

test_that("meta update, meta query [, short], and meta clear work as specified", {
  res <- run_manual_example(
    c(
      'use "bcg.dta", clear',
      'display "Q0"',
      "meta query",
      "meta esize npost nnegt nposc nnegc, random(dlaird)",
      'display "Q_SHORT"',
      "meta query, short",
      'display "UPD1"',
      "meta update, esize(lnrratio) studylabel(studylbl) level(90) nometashow",
      'display "Q_AFTER_UPD"',
      "meta query, short",
      'display "CLR"',
      "meta clear",
      'display "Q_CLEARED"',
      "meta query",
      "capture confirm variable _meta_es",
      'display "META_ES_RC=" _rc',
      "capture confirm variable npost",
      'display "NPOST_RC=" _rc'
    ),
    data = "bcg"
  )

  expect_identical(res$status, 0L, info = res$output)

  q0 <- manual_section(res, "Q0", "Q_SHORT")
  expect_manual_output_match(q0, "data not meta set")

  qs <- manual_section(res, "Q_SHORT", "UPD1")
  expect_manual_output_match(qs, "lnoratio|Log odds-ratio")
  expect_manual_output_match(qs, "DerSimonian-Laird|dlaird")

  u1 <- manual_section(res, "UPD1", "Q_AFTER_UPD")
  expect_manual_output_match(u1, "Type:\\s+lnrratio")
  expect_manual_output_match(u1, "Label:\\s+Log risk-ratio")
  expect_manual_output_match(u1, "Study label:\\s+studylbl")
  expect_manual_output_match(u1, "CI level:\\s+90%")
  expect_manual_output_match(u1, "Method:\\s+DerSimonian-Laird")

  qa <- manual_section(res, "Q_AFTER_UPD", "CLR")
  expect_manual_output_match(qa, "lnrratio|Log risk-ratio")

  qc <- manual_section(res, "Q_CLEARED")
  expect_manual_output_match(qc, "data not meta set")
  expect_true(manual_num(res, "META_ES_RC") != 0)
  expect_manual_num_approx(res, "NPOST_RC", 0, tol = 1e-12)
})
