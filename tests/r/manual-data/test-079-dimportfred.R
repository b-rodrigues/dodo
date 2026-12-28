# Stata 19 Data Management Reference Manual — import fred
# https://www.stata.com/manuals/dimportfred.pdf
#
# Example 1: A basic search and import
#   fredsearch us dollar yen exchange rate monthly
#   import fred EXJPUS
#   describe
#   list datestr daten EXJPUS in 1/5
#   char list EXJPUS[]
#
# This example requires a valid FRED API key installed with set fredkey.
# The manual notes that the last observation date advances as FRED is
# updated, so assertions check the documented structure and early values
# rather than a fixed end date.

test_that("dimportfred: manual example 1 searches and imports EXJPUS", {
  skip("Requires external FRED API access and key")
  res <- run_manual_example(c(
    "fredsearch us dollar yen exchange rate monthly",
    "import fred EXJPUS",
    "describe",
    "list datestr daten EXJPUS in 1/5",
    "char list EXJPUS[]"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Series ID\\s+Title\\s+Data range\\s+Frequency")
  expect_manual_output_match(res, "EXJPUS\\s+Japanese Yen to .*\\s+1971-01-01 to \\d{4}-\\d{2}-\\d{2}\\s+Monthly")
  expect_manual_output_match(res, "Total:\\s+1")
  expect_manual_output_match(res, "# of series imported: 1")
  expect_manual_output_match(res, "highest frequency:\\s+Monthly")
  expect_manual_output_match(res, "lowest frequency:\\s+Monthly")
  expect_manual_output_match(res, "datestr\\s+str10\\s+%-10s\\s+observation date")
  expect_manual_output_match(res, "daten\\s+int\\s+%td\\s+numeric \\(daily\\) date")
  expect_manual_output_match(res, "EXJPUS\\s+float\\s+%9\\.0g\\s+Japanese Yen to U\\.S\\. Dollar Spot")
  expect_manual_output_match(res, "1971-01-01\\s+01jan1971\\s+358\\.02")
  expect_manual_output_match(res, "1971-02-01\\s+01feb1971\\s+357\\.545")
  expect_manual_output_match(res, "1971-03-01\\s+01mar1971\\s+357\\.5187")
  expect_manual_output_match(res, "1971-04-01\\s+01apr1971\\s+357\\.5032")
  expect_manual_output_match(res, "1971-05-01\\s+01may1971\\s+357\\.413")
  expect_manual_output_match(res, "EXJPUS\\[Title\\]:\\s+Japanese Yen to U\\.S\\. Dollar Spot Exchange Rate")
  expect_manual_output_match(res, "EXJPUS\\[Series_ID\\]:\\s+EXJPUS")
  expect_manual_output_match(res, "EXJPUS\\[Frequency\\]:\\s+Monthly")
})
