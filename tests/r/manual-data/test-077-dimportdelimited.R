# Stata 19 Data Management Reference Manual — import delimited
# https://www.stata.com/manuals/dimportdelimited.pdf
#
# Examples 1-6 use the manual's auto.csv and auto.txt input files:
#   import delimited "auto"
#   import delimited "auto", rowrange(2:4) colrange(1:4)
#   import delimited "auto.txt"                // (1 var, 10 obs)
#   import delimited "auto.txt", delimiters(" ", collapse)
#   import delimited make price mpg rep78 foreign using auto.txt, delimiters(" ", collapse) numericcols(4)
#   export delimited "myauto"
#   export delimited make mpg rep78 in 1/5 using "myauto", replace

auto_csv <- c(
  "make,price,mpg,rep78,foreign",
  "\"AMC Concord\",4099,22,3,\"Domestic\"",
  "\"AMC Pacer\",4749,17,3,\"Domestic\"",
  "\"AMC Spirit\",3799,22,,\"Domestic\"",
  "\"Buick Century\",4816,20,3,\"Domestic\"",
  "\"Buick Electra\",7827,15,4,\"Domestic\"",
  "\"Buick LeSabre\",5788,18,3,\"Domestic\"",
  "\"Buick Opel\",4453,26,,\"Domestic\"",
  "\"Buick Regal\",5189,20,3,\"Domestic\"",
  "\"Buick Riviera\",10372,16,3,\"Domestic\"",
  "\"Buick Skylark\",4082,19,3,\"Domestic\""
)
auto_txt <- c(
  "\"AMC Concord\"   4099     22     3     \"Domestic\"",
  "\"AMC Pacer\"     4749     17     3     \"Domestic\"",
  "\"AMC Spirit\"    3799     22     NA    \"Domestic\"",
  "\"Buick Century\" 4816     20     3     \"Domestic\"",
  "\"Buick Electra\" 7827     15     4     \"Domestic\"",
  "\"Buick LeSabre\" 5788     18     3     \"Domestic\"",
  "\"Buick Opel\"    4453     26     NA    \"Domestic\"",
  "\"Buick Regal\"   5189     20     3     \"Domestic\"",
  "\"Buick Riviera\" 10372    16     3     \"Domestic\"",
  "\"Buick Skylark\" 4082     19     3     \"Domestic\""
)

test_that("dimportdelimited: manual example 1 imports all auto.csv data", {
  res <- run_manual_example(
    c(
      "import delimited \"auto\"",
      "list"
    ),
    files = list("auto.csv" = auto_csv)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(5 vars, 10 obs\\)")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+4099\\s+22\\s+3\\s+Domestic")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+3799\\s+22\\s+\\.\\s+Domestic")
  expect_manual_output_match(res, "10\\.\\s+Buick Skylark\\s+4082\\s+19\\s+3\\s+Domestic")
})

test_that("dimportdelimited: manual example 2 imports a row and column subset", {
  res <- run_manual_example(
    c(
      "import delimited \"auto\", rowrange(2:4) colrange(1:4)",
      "list"
    ),
    files = list("auto.csv" = auto_csv)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(4 vars, 3 obs\\)")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+4099\\s+22\\s+3")
  expect_manual_output_match(res, "2\\.\\s+AMC Pacer\\s+4749\\s+17\\s+3")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+3799\\s+22\\s+\\.\\s*$")
})

test_that("dimportdelimited: manual example 3 detects whitespace and uses delimiters()", {
  res <- run_manual_example(
    c(
      "import delimited \"auto.txt\"",
      "describe",
      "clear",
      "import delimited \"auto.txt\", delimiters(\" \", collapse)",
      "describe",
      "clear",
      "import delimited make price mpg rep78 foreign using auto.txt, delimiters(\" \", collapse)",
      "list"
    ),
    files = list("auto.txt" = auto_txt)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 var, 10 obs\\)")
  expect_manual_output_match(res, "\\(5 vars, 10 obs\\)")
  expect_manual_output_match(res, "v1\\s+str13\\s+%13s")
  expect_manual_output_match(res, "v2\\s+int\\s+%8\\.0g")
  expect_manual_output_match(res, "v3\\s+byte\\s+%8\\.0g")
  expect_manual_output_match(res, "v4\\s+str2\\s+%9s")
  expect_manual_output_match(res, "v5\\s+str8\\s+%9s")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\s+4099\\s+22\\s+3\\s+Domestic")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+3799\\s+22\\s+NA\\s+Domestic")
})

test_that("dimportdelimited: manual example 4 forces rep78 to numeric", {
  res <- run_manual_example(
    c(
      "import delimited make price mpg rep78 foreign using \"auto.txt\", delimiters(\" \", collapse) numericcols(4)",
      "describe",
      "list"
    ),
    files = list("auto.txt" = auto_txt)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "rep78\\s+int\\s+%8\\.0g")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\s+3799\\s+22\\s+\\.\\s+Domestic")
  expect_manual_output_match(res, "7\\.\\s+Buick Opel\\s+4453\\s+26\\s+\\.\\s+Domestic")
})

test_that("dimportdelimited: manual examples 5 and 6 export CSV and a subset", {
  res <- run_manual_example(
    c(
      "import delimited make price mpg rep78 foreign using \"auto.txt\", delimiters(\" \", collapse) numericcols(4)",
      "export delimited \"myauto\"",
      "type \"myauto.csv\"",
      "export delimited make mpg rep78 in 1/5 using \"myauto\", replace",
      "type \"myauto.csv\""
    ),
    files = list("auto.txt" = auto_txt)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file myauto\\.csv saved")
  expect_manual_output_match(res, "^make,price,mpg,rep78,foreign$")
  expect_manual_output_match(res, "^AMC Concord,4099,22,3,Domestic$")
  expect_manual_output_match(res, "^AMC Spirit,3799,22,,Domestic$")
  expect_manual_output_match(res, "^Buick Skylark,4082,19,3,Domestic$")
  expect_manual_output_match(res, "^make,mpg,rep78$")
  expect_manual_output_match(res, "^AMC Concord,22,3$")
  expect_manual_output_match(res, "^Buick Electra,15,4$")
})

test_that("dimportdelimited: R oracle checks the auto CSV and TXT fixtures", {
  df_csv <- read.csv(text = paste(auto_csv, collapse = "\n"),
                     stringsAsFactors = FALSE)
  expect_equal(dim(df_csv), c(10L, 5L))
  expect_equal(df_csv$make[1], "AMC Concord")
  expect_equal(df_csv$price[9], 10372)
  expect_equal(sum(is.na(df_csv$rep78)), 2L)
  expect_equal(df_csv$foreign[1], "Domestic")
  df_txt <- read.table(text = auto_txt, header = FALSE, sep = "",
                       quote = "\"", stringsAsFactors = FALSE,
                       na.strings = "NA")
  expect_equal(dim(df_txt), c(10L, 5L))
  expect_true(is.na(df_txt$V4[3]))
  expect_equal(df_txt$V2[9], 10372)
})
