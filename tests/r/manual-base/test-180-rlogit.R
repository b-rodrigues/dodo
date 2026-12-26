# Stata 19 Base Reference Manual — logit
# https://www.stata.com/manuals/rlogit.pdf
#
#   use "auto.dta"
#   keep make mpg weight foreign
#   describe
#   inspect foreign
#   logit foreign weight mpg

test_that("logit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "logit foreign weight mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "weight\\s+-\\.0039067\\s+\\.0010116\\s+-3\\.86\\s+0\\.000\\s+-\\.0058894\\s+-\\.001924")
  expect_manual_output_match(res, "mpg\\s+-\\.1685869\\s+\\.0919175\\s+-1\\.83\\s+0\\.067\\s+-\\.3487418\\s+\\.011568")
  expect_manual_output_match(res, "_cons\\s+13\\.70837\\s+4\\.518709\\s+3\\.03\\s+0\\.002\\s+4\\.851859\\s+22\\.56487")
})

test_that("logit: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

