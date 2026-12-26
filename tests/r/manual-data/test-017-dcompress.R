# Stata 19 Data Management Reference Manual — compress
# https://www.stata.com/manuals/dcompress.pdf
#
# Example 1:
#   use "compxmp2.dta"
#   compress
#   compress

test_that("dcompress: manual example 1 reports storage changes and savings", {
  res <- run_manual_example(
    c(
      "use \"compxmp2.dta\"",
      "compress",
      "compress"
    ),
    data = c("compxmp2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "variable mpg was float now byte")
  expect_manual_output_match(res, "variable price was long now int")
  expect_manual_output_match(res, "variable yenprice was double now long")
  expect_manual_output_match(res, "variable weight was double now int")
  expect_manual_output_match(res, "variable make was str26 now str17")
  expect_manual_output_match(res, "\\(1,776 bytes saved\\)")
  expect_manual_output_match(res, "\\(0 bytes saved\\)")
})

test_that("dcompress: R oracle validates the compxmp2 compression facts", {
  d <- manual_read_df("compxmp2")
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
  expect_true(all(c("mpg", "price", "yenprice", "weight", "make") %in% names(d)))
  expect_equal(max(nchar(as.character(d$make))), 17L)
  expect_true(max(d$mpg) <= 127 && min(d$mpg) >= -127)
  expect_true(max(d$weight) <= 32767 && min(d$weight) >= -32767)
})
