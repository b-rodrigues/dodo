# Stata 19 Data Management Reference Manual — infile (fixed format)
# https://www.stata.com/manuals/dinfilefixedformat.pdf
#
# Example 1: A simple dictionary with data
#   infile using highway
# Example 2: Specifying variable labels
# Example 3: Specifying variable storage types
# Example 4: Reading string variables (emp.dct)
# Example 6: Separate the dictionary and data files

test_that("dinfilefixedformat: manual example 1 reads highway.dct and data", {
  dct <- c(
    "infile dictionary {",
    "        acc_rate spdlimit acc_pts",
    "}",
    "4.58 55 4.6",
    "2.86 60 4.4",
    "1.61 . 2.2",
    "3.02 60 4.7"
  )
  res <- run_manual_example(
    c("infile using highway", "list"),
    files = list("highway.dct" = dct)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "infile dictionary \\{")
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+4\\.6")
  expect_manual_output_match(res, "2\\.\\s+2\\.86\\s+60\\s+4\\.4")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2")
  expect_manual_output_match(res, "4\\.\\s+3\\.02\\s+60\\s+4\\.7")
})

test_that("dinfilefixedformat: manual examples 2 and 3 assign labels and storage types", {
  dct <- c(
    "infile dictionary {",
    "        double acc_rate \"Acc. Rate/Million Miles\"",
    "        byte   spdlimit \"Speed Limit (mph)\"",
    "               acc_pts   \"Access Pts/Mile\"",
    "}",
    "4.58 55 4.6",
    "2.86 60 4.4",
    "1.61 . 2.2",
    "3.02 60 4.7"
  )
  res <- run_manual_example(
    c("infile using highway", "describe", "list"),
    files = list("highway.dct" = dct)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "acc_rate\\s+double\\s+.*Acc\\. Rate/Million Miles")
  expect_manual_output_match(res, "spdlimit\\s+byte\\s+.*Speed Limit \\(mph\\)")
  expect_manual_output_match(res, "acc_pts\\s+float\\s+.*Access Pts/Mile")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2")
})

test_that("dinfilefixedformat: manual example 4 reads quoted strings", {
  dct <- c(
    "infile dictionary {",
    "        str20 name        \"Name\"",
    "              age         \"Age\"",
    "          int sex         \"Sex coded 0 male 1 female\"",
    "}",
    "\"Lisa Gilmore\" 25 1",
    "Branton 32 1",
    "'Bill Ross' 27 0"
  )
  res <- run_manual_example(
    c("infile using emp", "describe", "list"),
    files = list("emp.dct" = dct)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "name\\s+str20\\s+.*Name")
  expect_manual_output_match(res, "age\\s+float\\s+.*Age")
  expect_manual_output_match(res, "sex\\s+int\\s+.*Sex coded 0 male 1 female")
  expect_manual_output_match(res, "1\\.\\s+Lisa Gilmore\\s+25\\s+1")
  expect_manual_output_match(res, "2\\.\\s+Branton\\s+32\\s+1")
  expect_manual_output_match(res, "3\\.\\s+Bill Ross\\s+27\\s+0")
})

test_that("dinfilefixedformat: manual example 6 reads separate dictionary and data", {
  dct <- c(
    "infile dictionary using highway {",
    "        acc_rate \"Acc. Rate/Million Miles\"",
    "        spdlimit \"Speed Limit (mph)\"",
    "        acc_pts \"Access Pts/Mile\"",
    "}"
  )
  raw <- c("4.58 55 4.6", "2.86 60 4.4", "1.61 . 2.2", "3.02 60 4.7")
  res <- run_manual_example(
    c("infile using highway", "list"),
    files = list("highway.dct" = dct, "highway.raw" = raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+4\\.6")
})

test_that("dinfilefixedformat: R oracle checks the highway fixture values", {
  raw <- c("4.58 55 4.6", "2.86 60 4.4", "1.61 . 2.2", "3.02 60 4.7")
  vals <- read.table(text = raw, header = FALSE, na.strings = ".",
                     col.names = c("acc_rate", "spdlimit", "acc_pts"))
  expect_equal(nrow(vals), 4L)
  expect_equal(vals$acc_rate, c(4.58, 2.86, 1.61, 3.02))
  expect_true(is.na(vals$spdlimit[3]))
  expect_equal(vals$acc_pts, c(4.6, 4.4, 2.2, 4.7))
})
