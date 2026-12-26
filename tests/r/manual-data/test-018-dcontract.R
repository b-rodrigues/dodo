# Stata 19 Data Management Reference Manual — dcontract
# https://www.stata.com/manuals/dcontract.pdf
#
#   use "auto2.dta"
#   contract rep78 foreign
#   list
#   use "auto2,.dta", clear
#   contract rep78 foreign, zero
#   list

test_that("dcontract: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\"",
      "contract rep78 foreign",
      "list",
      "use \"auto2,.dta\", clear",
      "contract rep78 foreign, zero",
      "list"
    )
    , data = c("auto2", "auto2,")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcontract: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auto2")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

