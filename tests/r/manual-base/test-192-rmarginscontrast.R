# Stata 19 Base Reference Manual — marginscontrast
# https://www.stata.com/manuals/rmarginscontrast.pdf
#
#   use "margex.dta"
#   logistic outcome i.sex i.group
#   margins sex
#   margins r.sex
#   margins r.sex, contrast
#   margins sex group, contrast

test_that("marginscontrast: manual example output", {
  res <- run_manual_example(
    c(
      "use \"margex.dta\"",
      "logistic outcome i.sex i.group",
      "margins sex",
      "margins r.sex",
      "margins r.sex, contrast",
      "margins sex group, contrast"
    )
    , data = c("margex")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
  expect_manual_output_match(res, "Male\\s+\\.1286796\\s+\\.0111424\\s+11\\.55\\s+0\\.000\\s+\\.106841\\s+\\.1505182")
  expect_manual_output_match(res, "Female\\s+\\.1905087\\s+\\.0089719\\s+21\\.23\\s+0\\.000\\s+\\.1729241\\s+\\.2080933")
  expect_manual_output_match(res, "Contrasts\\s+of\\s+predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+3,000")
})

test_that("marginscontrast: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("margex")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 3000L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

