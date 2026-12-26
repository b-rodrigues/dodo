# Stata 19 Data Management Reference Manual — dclonevar
# https://www.stata.com/manuals/dclonevar.pdf
#
#   use "travel.dta"
#   describe mode
#   label list travel
#   clonevar airtrain = mode if mode == 1 | mode == 2
#   describe mode airtrain
#   list mode airtrain in 1/5

test_that("dclonevar: manual example output", {
  res <- run_manual_example(
    c(
      "use \"travel.dta\"",
      "describe mode",
      "label list travel",
      "clonevar airtrain = mode if mode == 1 | mode == 2",
      "describe mode airtrain",
      "list mode airtrain in 1/5"
    )
    , data = c("travel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dclonevar: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("travel")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

