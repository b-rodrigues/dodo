# Stata 19 Base Reference Manual — qc
# https://www.stata.com/manuals/rqc.pdf
#
#   use "ncu.dta"
#   describe
#   list in 1/5
#   cchart defects day, title(c chart for nonconforming transistors)

test_that("qc: manual example output", {
  res <- run_manual_example(
    c(
      "use \"ncu.dta\"",
      "describe",
      "list in 1/5",
      "cchart defects day, title(c chart for nonconforming transistors)"
    )
    , data = c("ncu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("qc: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ncu")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 30L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

