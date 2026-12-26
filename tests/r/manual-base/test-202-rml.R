# Stata 19 Base Reference Manual — ml
# https://www.stata.com/manuals/rml.pdf
#
#   use "auto.dta"
#   ml model lf myprobit (foreign = mpg weight)
#   ml maximize

test_that("ml: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "ml model lf myprobit (foreign = mpg weight)",
      "ml maximize"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "mpg\\s+-\\.1039503\\s+\\.0515689\\s+-2\\.02\\s+0\\.044\\s+-\\.2050235\\s+-\\.0028772")
  expect_manual_output_match(res, "weight\\s+-\\.0023355\\s+\\.0005661\\s+-4\\.13\\s+0\\.000\\s+-\\.003445\\s+-\\.0012261")
  expect_manual_output_match(res, "_cons\\s+8\\.275464\\s+2\\.554142\\s+3\\.24\\s+0\\.001\\s+3\\.269438\\s+13\\.28149")
})

test_that("ml: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

