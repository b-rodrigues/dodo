# Stata 19 Data Management Reference Manual — destring
# https://www.stata.com/manuals/ddestring.pdf
#
# Example 1:
#   use "destring1.dta"
#   describe
#   list
#   destring, replace
#   describe
#   list

test_that("ddestring: manual example 1 converts all string variables to numeric", {
  res <- run_manual_example(
    c(
      "use \"destring1.dta\"",
      "describe",
      "list",
      "destring, replace",
      "describe",
      "list"
    ),
    data = c("destring1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+10")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "id\\s+str3\\s+%9s")
  expect_manual_output_match(res, "total\\s+str5\\s+%9s")
  expect_manual_output_match(res, "1\\.\\s+111\\s+243\\s+1234\\s+543\\s+23423")
  expect_manual_output_match(res, "id: all characters numeric; replaced as int")
  expect_manual_output_match(res, "total: all characters numeric; replaced as long")
  expect_manual_output_match(res, "id\\s+int\\s+%10\\.0g")
  expect_manual_output_match(res, "total\\s+long\\s+%10\\.0g")
  expect_manual_output_match(res, "10\\.\\s+555\\s+890\\s+6543\\s+423\\s+19234")
})

test_that("ddestring: R oracle validates destring1 values and types", {
  raw <- haven::read_dta(manual_data_path("destring1"))
  expect_equal(nrow(raw), 10L)
  expect_equal(names(raw), c("id", "num", "code", "total", "income"))
  expect_true(all(vapply(raw, is.character, logical(1))))
  d <- manual_read_df("destring1")
  expect_equal(as.integer(d$id), rep(c(111, 222, 333, 444, 555), times = c(3, 1, 3, 2, 1)))
  expect_equal(as.numeric(d$income),
               c(23423, 12654, 43658, 23546, 21432, 12987, 9823, 32980, 18565, 19234))
  expect_true(all(vapply(d, function(x) all(grepl("^-?[0-9]+$", x)), logical(1))))
})
