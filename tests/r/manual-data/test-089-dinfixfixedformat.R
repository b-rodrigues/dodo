# Stata 19 Data Management Reference Manual — infix (fixed format)
# https://www.stata.com/manuals/dinfixfixedformat.pdf
#
# Example 1: infix dictionary embedded with data (highway.dct)
#   infix using highway
#   list
# Example 2: Reading multiple lines per observation (mydata1.dct,
#            mydata2.dct, mydata.raw)
#   infix using mydata1
#   list in 1/2
# Also: infix specifications directly on the command line.

test_that("dinfixfixedformat: manual example 1 reads embedded dictionary and data", {
  dct <- c(
    "infix dictionary {",
    "        acc_rate 1-4",
    "        spdlimit 6-7",
    "        acc_pts 9-11",
    "}",
    "4.58 55 .46",
    "2.86 60 4.4",
    "1.61    2.2",
    "3.02 60 4.7"
  )
  res <- run_manual_example(
    c("infix using highway", "list"),
    files = list("highway.dct" = dct)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "infix dictionary \\{")
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+\\.46")
  expect_manual_output_match(res, "2\\.\\s+2\\.86\\s+60\\s+4\\.4")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2")
  expect_manual_output_match(res, "4\\.\\s+3\\.02\\s+60\\s+4\\.7")
})

test_that("dinfixfixedformat: command-line specifications read fixed columns", {
  raw <- c("4.58 55 .46", "2.86 60 4.4", "1.61    2.2", "3.02 60 4.7")
  res <- run_manual_example(
    c(
      "infix acc_rate 1-4 spdlimit 6-7 acc_pts 9-11 using highway.raw",
      "list"
    ),
    files = list("highway.raw" = raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+\\.46")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2")
})

test_that("dinfixfixedformat: manual example 2 reads three-line observations", {
  raw <- c(
    "id income educ / sex age / rcode, answers to questions 1-5",
    "1024 25000 HS",
    "     Male   28",
    "     1 1 9 5 0 3",
    "1025 27000 C",
    "     Female 24",
    "     0 2 2 1 1 3",
    "1035 26000 HS",
    "     Male   32",
    "     1 1 0 3 2 1",
    "1036 25000 C",
    "     Female 25",
    "     1 3 1 2 3 2"
  )
  dct1 <- c(
    "infix dictionary using mydata {",
    "    2 first",
    "    3 lines",
    "    1:    id       1-4",
    "          income   6-10",
    "          str educ 12-13",
    "    2:    str sex 6-11",
    "          int age 13-14",
    "    3:    rcode    6",
    "          q1-q5    7-16",
    "}"
  )
  dct2 <- c(
    "infix dictionary using mydata {",
    "    2 first",
    "    3 lines",
    "          id       1: 1-4",
    "          income   1: 6-10",
    "          str educ 1:12-13",
    "          str sex 2: 6-11",
    "          age      2:13-14",
    "          rcode    3: 6",
    "          q1-q5    3: 7-16",
    "}"
  )
  res <- run_manual_example(
    c(
      "infix using mydata1",
      "list in 1/2",
      "clear",
      "infix using mydata2",
      "list in 1/2"
    ),
    files = list("mydata.raw" = raw, "mydata1.dct" = dct1, "mydata2.dct" = dct2)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 observations read\\)")
  expect_manual_output_match(res, "1\\.\\s+1024\\s+25000\\s+HS\\s+Male\\s+28\\s+1\\s+1\\s+9\\s+5\\s+0\\s+3")
  expect_manual_output_match(res, "2\\.\\s+1025\\s+27000\\s+C\\s+Female\\s+24\\s+0\\s+2\\s+2\\s+1\\s+1\\s+3")
  # The alternate dictionary reorders 1: before 2:, but yields identical rows.
  expect_manual_output_match(res, "id\\s+income\\s+educ\\s+sex\\s+age")
})

test_that("dinfixfixedformat: R oracle confirms the fixed-column fixtures", {
  raw <- c("4.58 55 .46", "2.86 60 4.4", "1.61    2.2", "3.02 60 4.7")
  acc <- as.numeric(substr(raw, 1, 4))
  spd <- as.numeric(substr(raw, 6, 7))
  pts <- as.numeric(substr(raw, 9, 11))
  expect_equal(acc, c(4.58, 2.86, 1.61, 3.02))
  expect_true(is.na(spd[3]))
  expect_equal(pts, c(0.46, 4.4, 2.2, 4.7))
})
