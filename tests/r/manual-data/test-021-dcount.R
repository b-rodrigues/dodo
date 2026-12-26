# Stata 19 Data Management Reference Manual — dcount
# https://www.stata.com/manuals/dcount.pdf
#
#   use "countxmpl.dta"
#   count
#   count if sex==3
#   by division: count if sex==3

test_that("dcount: manual example output", {
  res <- run_manual_example(
    c(
      "use \"countxmpl.dta\"",
      "count",
      "count if sex==3",
      "by division: count if sex==3"
    )
    , data = c("countxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcount: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("countxmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

