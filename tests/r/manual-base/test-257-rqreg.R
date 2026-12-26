# Stata 19 Base Reference Manual — qreg
# https://www.stata.com/manuals/rqreg.pdf
#
#   use "twogrp.dta"
#   list
#   qreg y x

test_that("qreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"twogrp.dta\"",
      "list",
      "qreg y x"
    )
    , data = c("twogrp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10")
  expect_manual_output_match(res, "x\\s+17\\s+18\\.23213\\s+0\\.93\\s+0\\.378\\s+-25\\.04338\\s+59\\.04338")
  expect_manual_output_match(res, "_cons\\s+3\\s+12\\.89207\\s+0\\.23\\s+0\\.822\\s+-26\\.72916\\s+32\\.72916")
})

test_that("qreg: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("twogrp")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 10L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

