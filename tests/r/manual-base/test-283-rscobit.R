# Stata 19 Base Reference Manual — scobit
# https://www.stata.com/manuals/rscobit.pdf
#
#   use "auto.dta"
#   keep make mpg weight foreign
#   describe
#   inspect foreign
#   scobit foreign mpg

test_that("scobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "scobit foreign mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Skewed\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "mpg\\s+\\.1813879\\s+\\.2407362\\s+0\\.75\\s+0\\.451\\s+-\\.2904463\\s+\\.6532222")
  expect_manual_output_match(res, "_cons\\s+-4\\.274883\\s+1\\.399305\\s+-3\\.06\\s+0\\.002\\s+-7\\.017471\\s+-1\\.532295")
  expect_manual_output_match(res, "alpha\\s+\\.6407983\\s+2\\.486224\\s+\\.0003193\\s+1286\\.133")
})

test_that("scobit: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

