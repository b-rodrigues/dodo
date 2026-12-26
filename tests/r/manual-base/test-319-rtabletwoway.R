# Stata 19 Base Reference Manual — tabletwoway
# https://www.stata.com/manuals/rtabletwoway.pdf
#
#   use "nhanes2l.dta"
#   table hlthstat region
#   table hlthstat region, missing
#   1        1                           2
#   table hlthstat region, missing zerocounts
#   1        1        0        0         2
#   table hlthstat region, statistic(percent)
#   table hlthstat region, statistic(percent, across(region))
#   table hlthstat region, statistic(percent, across(hlthstat))
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat))
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) nototals
#   table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region)

test_that("tabletwoway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table hlthstat region",
      "table hlthstat region, missing",
      "1        1                           2",
      "table hlthstat region, missing zerocounts",
      "1        1        0        0         2",
      "table hlthstat region, statistic(percent)",
      "table hlthstat region, statistic(percent, across(region))",
      "table hlthstat region, statistic(percent, across(hlthstat))",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat))",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) nototals",
      "table hlthstat region, statistic(frequency) statistic(percent, across(hlthstat)) totals(region)"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Excellent\\s+562\\s+730\\s+546\\s+569\\s+2,407")
  expect_manual_output_match(res, "Good\\s+631\\s+735\\s+807\\s+765\\s+2,938")
  expect_manual_output_match(res, "Fair\\s+257\\s+419\\s+532\\s+462\\s+1,670")
  expect_manual_output_match(res, "Poor\\s+77\\s+167\\s+317\\s+168\\s+729")
})

test_that("tabletwoway: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

