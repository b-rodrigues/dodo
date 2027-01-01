# Stata 19 Multiple-Imputation Reference Manual — mi xeq
# https://www.stata.com/manuals/mimixeq.pdf

test_that("mi xeq runs commands on m=0..M and numlists and returns r() from last m", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi xeq: summarize b",
      'display "ALL_LAST_MEAN=" %12.6f r(mean)',
      "mi xeq 1: summarize b",
      'display "M1_MEAN=" %12.6f r(mean)',
      "mi xeq 0: summarize b",
      'display "M0_MEAN=" %12.6f r(mean)',
      "mi xeq 1 2: count if !missing(b); summarize b",
      'display "MULTI_MEAN=" %12.6f r(mean)',
      "mi convert flongsep xeqfs, clear",
      "mi xeq: generate b_plus1 = b + 1",
      "mi extract 2, clear",
      'display "FS_M2_BP1=" b_plus1[2]',
      "mi erase xeqfs"
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "ALL_LAST_MEAN"), mean(c(2, 5.5)), tolerance = 1e-6)
  expect_equal(manual_num(res, "M1_MEAN"), mean(c(2, 4.5)), tolerance = 1e-6)
  expect_equal(manual_num(res, "M0_MEAN"), 2, tolerance = 1e-6)
  expect_equal(manual_num(res, "MULTI_MEAN"), mean(c(2, 5.5)), tolerance = 1e-6)
  expect_equal(manual_num(res, "FS_M2_BP1"), 6.5, tolerance = 1e-6)
})
