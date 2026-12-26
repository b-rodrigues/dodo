# Stata 19 Base Reference Manual — scobitpostestimation
# https://www.stata.com/manuals/rscobitpostestimation.pdf
#
#   use "auto.dta"
#   keep make mpg weight foreign
#   scobit foreign mpg
#   predict p
#   summarize foreign p

test_that("scobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight foreign",
      "scobit foreign mpg",
      "predict p",
      "summarize foreign p"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "foreign\\s+74\\s+\\.2972973\\s+\\.4601885\\s+0\\s+1")
  expect_manual_output_match(res, "p\\s+74\\s+\\.2974049\\s+\\.182352\\s+\\.0714664\\s+\\.871624")
})

test_that("scobitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

