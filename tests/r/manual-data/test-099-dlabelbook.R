# Stata 19 Data Management Reference Manual — dlabelbook
# https://www.stata.com/manuals/dlabelbook.pdf
#
#   use "labelbook1.dta"
#   labelbook agree5 divlabor noyes
#   use "labelbook2.dta"
#   labelbook sports, alpha

test_that("dlabelbook: manual example output", {
  res <- run_manual_example(
    c(
      "use \"labelbook1.dta\"",
      "labelbook agree5 divlabor noyes",
      "use \"labelbook2.dta\"",
      "labelbook sports, alpha"
    )
    , data = c("labelbook1", "labelbook2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dlabelbook: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("labelbook1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

