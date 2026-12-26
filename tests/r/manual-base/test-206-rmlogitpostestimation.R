# Stata 19 Base Reference Manual — mlogitpostestimation
# https://www.stata.com/manuals/rmlogitpostestimation.pdf
#
#   use "sysdsn1.dta"
#   mlogit insure age i.male i.nonwhite i.site
#   predict p1 if e(sample), outcome(1)
#   summarize p1
#   predict p2 if e(sample), outcome(Prepaid)
#   summarize p2

test_that("mlogitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"sysdsn1.dta\"",
      "mlogit insure age i.male i.nonwhite i.site",
      "predict p1 if e(sample), outcome(1)",
      "summarize p1",
      "predict p2 if e(sample), outcome(Prepaid)",
      "summarize p2"
    )
    , data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p1\\s+615\\s+\\.4764228\\s+\\.1032279\\s+\\.1698142\\s+\\.71939")
  expect_manual_output_match(res, "p2\\s+615\\s+\\.4504065\\s+\\.1125962\\s+\\.1964103\\s+\\.7885724")
})

test_that("mlogitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

