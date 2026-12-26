# Stata 19 Base Reference Manual — slogitpostestimation
# https://www.stata.com/manuals/rslogitpostestimation.pdf
#
#   use "sysdsn1.dta"
#   slogit insure age male nonwhite i.site, dim(1) base(1) nolog
#   predict pIndemnity pPrepaid pUninsure, p
#   list pIndemnity pPrepaid pUninsure insure in 1/10

test_that("slogitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"sysdsn1.dta\"",
      "slogit insure age male nonwhite i.site, dim(1) base(1) nolog",
      "predict pIndemnity pPrepaid pUninsure, p",
      "list pIndemnity pPrepaid pUninsure insure in 1/10"
    )
    , data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("slogitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

