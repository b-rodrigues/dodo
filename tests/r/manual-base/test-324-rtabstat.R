# Stata 19 Base Reference Manual — tabstat
# https://www.stata.com/manuals/rtabstat.pdf
#
#   use "auto.dta"
#   tabstat price weight mpg rep78, by(foreign)
#   tabstat price weight mpg rep78, by(foreign) stat(mean sd min max) nototal
#   tabstat price weight mpg rep78, by(foreign) stat(mean sd min max) long format
#   tabstat price weight mpg rep78, by(foreign) stat(min mean max) col(stat) long
#   tabstat price weight mpg rep78, stat(n mean cv q) col(stat)

test_that("tabstat: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "tabstat price weight mpg rep78, by(foreign)",
      "tabstat price weight mpg rep78, by(foreign) stat(mean sd min max) nototal",
      "tabstat price weight mpg rep78, by(foreign) stat(mean sd min max) long format",
      "tabstat price weight mpg rep78, by(foreign) stat(min mean max) col(stat) long",
      "tabstat price weight mpg rep78, stat(n mean cv q) col(stat)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Domestic\\s+6072\\.423\\s+3317\\.115\\s+19\\.82692\\s+3\\.020833")
  expect_manual_output_match(res, "Foreign\\s+6384\\.682\\s+2315\\.909\\s+24\\.77273\\s+4\\.285714")
  expect_manual_output_match(res, "SD\\s+3,097\\.1\\s+695\\.364\\s+4\\.7433\\s+\\.837666")
  expect_manual_output_match(res, "Min\\s+3,291\\s+1,800\\s+12\\s+1")
})

test_that("tabstat: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

