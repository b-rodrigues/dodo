# Stata 19 Base Reference Manual — orthog
# https://www.stata.com/manuals/rorthog.pdf
#
#   use "auto.dta"
#   correlate length weight headroom trunk
#   regress price length weight headroom trunk
#   orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)
#   regress price olength oweight oheadroom otrunk
#   matrix b = e(b)*inv(R)'
#   matrix list b

test_that("orthog: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "correlate length weight headroom trunk",
      "regress price length weight headroom trunk",
      "orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)",
      "regress price olength oweight oheadroom otrunk",
      "matrix b = e(b)*inv(R)'",
      "matrix list b"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "headroom\\s+0\\.5163\\s+0\\.4835\\s+1\\.0000")
  expect_manual_output_match(res, "trunk\\s+0\\.7266\\s+0\\.6722\\s+0\\.6620\\s+1\\.0000")
  expect_manual_output_match(res, "Model\\s+236016580\\s+4\\s+59004145\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+399048816\\s+69\\s+5783316\\.17\\s+R-squared\\s+=\\s+0\\.3716")
})

test_that("orthog: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

