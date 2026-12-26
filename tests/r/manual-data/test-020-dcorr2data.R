# Stata 19 Data Management Reference Manual — dcorr2data
# https://www.stata.com/manuals/dcorr2data.pdf
#
#   use "auto.dta"
#   regress weight length trunk
#   matrix list M
#   matrix list V
#   corr2data x y z, n(74) cov(V) means(M)
#   regress x y z

test_that("dcorr2data: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress weight length trunk",
      "matrix list M",
      "matrix list V",
      "corr2data x y z, n(74) cov(V) means(M)",
      "regress x y z"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+39482774\\.4\\s+2\\s+19741387\\.2\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+4611403\\.95\\s+71\\s+64949\\.3513\\s+R-squared\\s+=\\s+0\\.8954")
  expect_manual_output_match(res, "length\\s+33\\.83435\\s+1\\.949751\\s+17\\.35\\s+0\\.000\\s+29\\.94666\\s+37\\.72204")
  expect_manual_output_match(res, "trunk\\s+-5\\.83515\\s+10\\.14957\\s+-0\\.57\\s+0\\.567\\s+-26\\.07282\\s+14\\.40252")
})

test_that("dcorr2data: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

