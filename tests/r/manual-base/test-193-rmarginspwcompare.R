# Stata 19 Base Reference Manual — marginspwcompare
# https://www.stata.com/manuals/rmarginspwcompare.pdf
#
#   use "nhanes2.dta"
#   logistic highbp region##c.bmi
#   margins region, pwcompare
#   margins region, pwcompare(group)
#   margins region, pwcompare(group) mcompare(bonferroni)

test_that("marginspwcompare: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2.dta\"",
      "logistic highbp region##c.bmi",
      "margins region, pwcompare",
      "margins region, pwcompare(group)",
      "margins region, pwcompare(group) mcompare(bonferroni)"
    )
    , data = c("nhanes2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Pairwise\\s+comparisons\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+10,351")
  expect_manual_output_match(res, "Pairwise\\s+comparisons\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+10,351")
})

test_that("marginspwcompare: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 10351L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

