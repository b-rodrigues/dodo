# Stata 19 Data Management Reference Manual — dlabel
# https://www.stata.com/manuals/dlabel.pdf
#
#   use "hbp4.dta"
#   describe
#   label define yesno 0 "No" 1 "Yes"
#   label dir
#   label list yesno
#   label list

test_that("dlabel: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\"",
      "describe",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label dir",
      "label list yesno",
      "label list"
    )
    , data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dlabel: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hbp4")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 1130L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

