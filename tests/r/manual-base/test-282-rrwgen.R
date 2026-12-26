# Stata 19 Base Reference Manual — rwgen
# https://www.stata.com/manuals/rrwgen.pdf
#
#   use "auto.dta"
#   rwgen bsample freq_, reps(100) rseed(20)
#   list freq_1-freq_5 in 1/10
#   quietly summarize freq_1
#   display r(sum)
#   bootstrap, fweights(freq_1-freq_100): regress price weight i.foreign
#   regress price weight i.foreign [fweight=freq_1]

test_that("rwgen: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "rwgen bsample freq_, reps(100) rseed(20)",
      "list freq_1-freq_5 in 1/10",
      "quietly summarize freq_1",
      "display r(sum)",
      "bootstrap, fweights(freq_1-freq_100): regress price weight i.foreign",
      "regress price weight i.foreign [fweight=freq_1]"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "freq\\s+2,\\s+\\.\\s+\\.\\s+\\.\\s+,\\s+freq\\s+100\\.\\s+Below,\\s+we\\s+list\\s+the\\s+first\\s+10\\s+observations\\s+of\\s+freq\\s+1\\s+through\\s+freq\\s+5:")
  expect_manual_output_match(res, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "weight\\s+3\\.320737\\s+\\.493339\\s+6\\.73\\s+0\\.000\\s+2\\.35381\\s+4\\.287663")
  expect_manual_output_match(res, "Foreign\\s+3637\\.001\\s+584\\.5176\\s+6\\.22\\s+0\\.000\\s+2491\\.368\\s+4782\\.635")
})

test_that("rwgen: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

