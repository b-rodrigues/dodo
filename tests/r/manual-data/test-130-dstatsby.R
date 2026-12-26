# Stata 19 Data Management Reference Manual — dstatsby
# https://www.stata.com/manuals/dstatsby.pdf
#
#   use "auto2.dta"
#   statsby _b, by(foreign) verbose nodots: regress price weight length mpg
#   list
#   use "auto2,.dta", clear
#   statsby mpg=_b[mpg], by(foreign) nodots: regress price weight length mpg
#   list
#   use "auto2,.dta", clear
#   statsby _se, by(foreign) verbose nodots: regress price weight length mpg
#   list

test_that("dstatsby: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\"",
      "statsby _b, by(foreign) verbose nodots: regress price weight length mpg",
      "list",
      "use \"auto2,.dta\", clear",
      "statsby mpg=_b[mpg], by(foreign) nodots: regress price weight length mpg",
      "list",
      "use \"auto2,.dta\", clear",
      "statsby _se, by(foreign) verbose nodots: regress price weight length mpg",
      "list"
    )
    , data = c("auto2", "auto2,")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dstatsby: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auto2")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

