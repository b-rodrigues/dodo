# Stata 19 Base Reference Manual — tableoneway
# https://www.stata.com/manuals/rtableoneway.pdf
#
#   use "nhanes2l.dta"
#   table hlthstat
#   table hlthstat, missing
#   2
#   table hlthstat, statistic(frequency) statistic(percent)
#   table (result) (hlthstat), statistic(frequency) statistic(percent)
#   table () (hlthstat), statistic(freq) statistic(percent)
#   table (hlthstat result), statistic(frequency) statistic(percent)
#   table hlthstat, statistic(frequency) statistic(percent) nformat(%5.1f percent)
#   table hlthstat, statistic(frequency) statistic(percent) nformat(%5.1f percent) style(table-right)
#   collect label levels result frequency "Freq" percent "%", modify
#   collect preview

test_that("tableoneway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nhanes2l.dta\"",
      "table hlthstat",
      "table hlthstat, missing",
      "2",
      "table hlthstat, statistic(frequency) statistic(percent)",
      "table (result) (hlthstat), statistic(frequency) statistic(percent)",
      "table () (hlthstat), statistic(freq) statistic(percent)",
      "table (hlthstat result), statistic(frequency) statistic(percent)",
      "table hlthstat, statistic(frequency) statistic(percent) nformat(%5.1f percent)",
      "table hlthstat, statistic(frequency) statistic(percent) nformat(%5.1f percent) style(table-right)",
      "collect label levels result frequency \"Freq\" percent \"%\", modify",
      "collect preview"
    )
    , data = c("nhanes2l")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Excellent\\s+2,407\\s+23\\.29")
  expect_manual_output_match(res, "Good\\s+2,938\\s+28\\.43")
  expect_manual_output_match(res, "Fair\\s+1,670\\s+16\\.16")
  expect_manual_output_match(res, "Frequency\\s+2,407\\s+2,591\\s+2,938\\s+1,670\\s+729\\s+10,335")
})

test_that("tableoneway: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nhanes2l")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

