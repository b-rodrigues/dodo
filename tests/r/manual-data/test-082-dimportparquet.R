# Stata 19 Data Management Reference Manual — import parquet
# https://www.stata.com/manuals/dimportparquet.pdf
#
# Remarks and examples:
#   copy https://www.stata.com/examples/auto.parquet .
#   import parquet using auto, clear   // (12 vars, 74 obs)
#   (verify with list or browse)

test_that("dimportparquet: manual example imports auto.parquet", {
  skip("Binary Parquet format not yet implemented")
  parquet <- manual_cached_url("https://www.stata.com/examples/auto.parquet",
                               "auto.parquet")
  res <- run_manual_example(
    c(
      "import parquet using auto, clear",
      "describe",
      "list make price mpg in 1/5"
    ),
    local_files = list("auto.parquet" = parquet)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(12 vars, 74 obs\\)")
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+12")
  expect_manual_output_match(res, "make\\s+str17")
  expect_manual_output_match(res, "price\\s+int")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+4099\\s+22")
  expect_manual_output_match(res, "2\\.\\s+AMC Pacer\\s+4749\\s+17")
  expect_manual_output_match(res, "5\\.\\s+Buick Electra\\s+7827\\s+15")
})

test_that("dimportparquet: R oracle confirms auto dimensions and first values", {
  d <- manual_read_df("auto")
  expect_equal(dim(d), c(74L, 12L))
  expect_equal(d$make[1:5],
               c("AMC Concord", "AMC Pacer", "AMC Spirit", "Buick Century",
                 "Buick Electra"))
  expect_equal(d$price[1:5], c(4099, 4749, 3799, 4816, 7827))
  expect_equal(d$mpg[1:5], c(22, 17, 22, 20, 15))
})
