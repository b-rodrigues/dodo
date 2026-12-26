# Stata 19 Data Management Reference Manual — split
# https://www.stata.com/manuals/dsplit.pdf
#
# Remarks examples:
#   split var1, destring
#   split address, p(@)
#   egen machinename = ends(address), tail p(@)
#   generate machinename = substr(address, strpos(address,"@") + 1,.)
#   split case, p(" V " " V. " " VS " " VS. ")
#   list case if case2 == ""
#   split data, p(`=char(9)') destring
#   split data, p(")")

test_that("dsplit: manual example splits space-separated numeric strings with destring", {
  res <- run_manual_example(c(
    "clear",
    "input str20 var1",
    "\"1 2 3\"",
    "\"4 5\"",
    "end",
    "split var1, destring",
    "describe",
    "list var1 var11 var12 var13"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "var11\\s+(byte|int|long|float|double)")
  expect_manual_output_match(res, "var12\\s+(byte|int|long|float|double)")
  expect_manual_output_match(res, "1\\.\\s+1 2 3\\s+1\\s+2\\s+3\\s*$")
  expect_manual_output_match(res, "2\\.\\s+4 5\\s+4\\s+5\\s+\\.\\s*$")
})

test_that("dsplit: manual example splits email addresses at @", {
  res <- run_manual_example(c(
    "clear",
    "input str30 address",
    "\"tech-support@stata.com\"",
    "\"bob@example.org\"",
    "end",
    "split address, p(@)",
    "list address1 address2",
    "egen machinename = ends(address), tail p(@)",
    "generate machinename2 = substr(address, strpos(address,\"@\") + 1,.)",
    "list address1 address2 machinename machinename2"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+tech-support\\s+stata\\.com\\s+stata\\.com\\s+stata\\.com")
  expect_manual_output_match(res, "2\\.\\s+bob\\s+example\\.org\\s+example\\.org\\s+example\\.org")
})

test_that("dsplit: manual example splits legal cases on variant VS separators", {
  res <- run_manual_example(c(
    "clear",
    "input str40 case",
    "\"GOLIATH V DAVID\"",
    "\"SMITH VS. JONES\"",
    "\"NO SEPARATOR HERE\"",
    "end",
    "split case, p(\" V \" \" V. \" \" VS \" \" VS. \")",
    "list case case1 case2 if case2 == \"\"",
    "list case case1 case2"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+GOLIATH V DAVID\\s+GOLIATH\\s+DAVID")
  expect_manual_output_match(res, "2\\.\\s+SMITH VS\\. JONES\\s+SMITH\\s+JONES")
  expect_manual_output_match(res, "3\\.\\s+NO SEPARATOR HERE\\s+NO SEPARATOR HERE")
})

test_that("dsplit: manual example splits tab-separated and parenthesis fields", {
  res <- run_manual_example(c(
    "clear",
    "input str30 data",
    "\"1\\t2\\t3\"",
    "\"(1 2 3)\"",
    "end",
    "split data, p(`=char(9)') destring",
    "describe data1 data2 data3",
    "clear",
    "input str20 data",
    "\"(1 2 3)\"",
    "end",
    "split data, p(\")\")",
    "list data1"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "data1\\s+(byte|int|long|float|double)")
  expect_manual_output_match(res, "1\\.\\s+\\(1 2 3\\s*$")
})
