# Stata 19 Data Management Reference Manual — dxpose
# https://www.stata.com/manuals/dxpose.pdf
#
#   use "xposexmpl.dta"
#   list
#   xpose, clear varname
#   list
#   xpose, clear
#   list

test_that("dxpose: manual example output", {
  res <- run_manual_example(
    c(
      "use \"xposexmpl.dta\"",
      "list",
      "xpose, clear varname",
      "list",
      "xpose, clear",
      "list"
    )
    , data = c("xposexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dxpose: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("xposexmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

