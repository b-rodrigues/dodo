# Stata 19 Base Reference Manual — mprobitpostestimation
# https://www.stata.com/manuals/rmprobitpostestimation.pdf
#
#   use "sysdsn1.dta"
#   mprobit insure age male nonwhite i.site
#   predict p1-p3
#   list p1-p3 insure in 1/10
#   predict p1-p3 if e(sample)

test_that("mprobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"sysdsn1.dta\"",
      "mprobit insure age male nonwhite i.site",
      "predict p1-p3",
      "list p1-p3 insure in 1/10",
      "predict p1-p3 if e(sample)"
    )
    , data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("mprobitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

