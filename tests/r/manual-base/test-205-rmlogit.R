# Stata 19 Base Reference Manual — mlogit
# https://www.stata.com/manuals/rmlogit.pdf
#
#   use "sysdsn1.dta"
#   tabulate insure nonwhite, chi2 col
#   mlogit insure nonwhite

test_that("mlogit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"sysdsn1.dta\"",
      "tabulate insure nonwhite, chi2 col",
      "mlogit insure nonwhite"
    )
    , data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Indemnity\\s+251\\s+43\\s+294")
  expect_manual_output_match(res, "Prepaid\\s+208\\s+69\\s+277")
  expect_manual_output_match(res, "Uninsure\\s+36\\s+9\\s+45")
  expect_manual_output_match(res, "Multinomial\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+616")
})

test_that("mlogit: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 616L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

