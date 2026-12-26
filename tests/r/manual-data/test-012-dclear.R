# Stata 19 Data Management Reference Manual — dclear
# https://www.stata.com/manuals/dclear.pdf
#
#   use "bpwide.dta"
#   list in 1/5
#   replace bp_after = 145 in 3
#   clear
#   use "bpwide.dta"

test_that("dclear: manual example output", {
  res <- run_manual_example(
    c(
      "use \"bpwide.dta\"",
      "list in 1/5",
      "replace bp_after = 145 in 3",
      "clear",
      "use \"bpwide.dta\""
    )
    , data = c("bpwide")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dclear: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("bpwide")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

