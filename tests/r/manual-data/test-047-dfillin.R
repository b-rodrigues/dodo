# Stata 19 Data Management Reference Manual — dfillin
# https://www.stata.com/manuals/dfillin.pdf
#
#   use "fillin1.dta"
#   list
#   fillin sex race age_group
#   list, sepby(sex)

test_that("dfillin: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fillin1.dta\"",
      "list",
      "fillin sex race age_group",
      "list, sepby(sex)"
    )
    , data = c("fillin1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dfillin: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fillin1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

