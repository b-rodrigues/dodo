# Stata 19 Data Management Reference Manual — ddrop
# https://www.stata.com/manuals/ddrop.pdf
#
#   use "census11.dta"
#   describe
#   drop pop*
#   describe
#   drop marriage divorce mrgrate dvcrate
#   describe
#   by region: drop if _n==1
#   by region: drop if _n!=_N
#   drop in 1/2
#   drop _all
#   describe

test_that("ddrop: manual example output", {
  res <- run_manual_example(
    c(
      "use \"census11.dta\"",
      "describe",
      "drop pop*",
      "describe",
      "drop marriage divorce mrgrate dvcrate",
      "describe",
      "by region: drop if _n==1",
      "by region: drop if _n!=_N",
      "drop in 1/2",
      "drop _all",
      "describe"
    )
    , data = c("census11")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("ddrop: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census11")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 50L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

