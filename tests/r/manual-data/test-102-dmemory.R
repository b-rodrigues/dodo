# Stata 19 Data Management Reference Manual — memory
# https://www.stata.com/manuals/dmemory.pdf
#
# Examples:
#   sysuse auto
#   memory
#   query memory

test_that("dmemory: manual example reports memory usage and settings", {
  skip("Stata internal memory allocator settings are not applicable")
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "memory",
    "query memory"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Memory usage")
  expect_manual_output_match(res, "Used\\s+Allocated")
  expect_manual_output_match(res, "Data\\s+3,182\\s+100,663,296")
  expect_manual_output_match(res, "strLs\\s+0\\s+0")
  expect_manual_output_match(res, "Variable names, %fmts, \\.\\.\\.\\s+4,178\\s+396,279")
  expect_manual_output_match(res, "Overhead\\s+1,081,344\\s+1,082,136")
  expect_manual_output_match(res, "Stored results\\s+0\\s+0")
  expect_manual_output_match(res, "set maxvar\\s+5000\\s+2048-120000")
  expect_manual_output_match(res, "set niceness\\s+5\\s+0-10")
  expect_manual_output_match(res, "set adosize\\s+1000\\s+kilobytes")
})

test_that("dmemory: R oracle confirms the auto dataset size", {
  d <- manual_read_df("auto")
  expect_equal(nrow(d), 74L)
  expect_equal(ncol(d), 12L)
  expect_true(all(c("make", "price", "mpg", "weight") %in% names(d)))
})
