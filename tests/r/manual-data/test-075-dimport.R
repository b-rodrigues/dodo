# Stata 19 Data Management Reference Manual — import (overview)
# https://www.stata.com/manuals/dimport.pdf
#
# Example 1: Tab-separated data
#   type example1.raw, showtabs
#   import delimited a b c name gender using example1
# Example 2: Comma-separated data
#   import delimited using example2
# Example 3: Tab-separated data with double-quoted strings
#   type example3.raw, showtabs
#   infile byte (a b c) str15 name str1 gender using example3
#   or import delimited a b c name gender using example3

example1_raw <- c(
  "1\t0\t1\tJohn Smith\tm",
  "0\t0\t1\tPaul Lin\tm",
  "0\t1\t0\tJan Doe\tf",
  "0\t0\t.\tJulie McDonald\tf"
)
example2_raw <- c(
  "a,b,c,name,gender",
  "1,0,1,John Smith,m",
  "0,0,1,Paul Lin,m",
  "0,1,0,Jan Doe,f",
  "0,0,,Julie McDonald,f"
)
example3_raw <- c(
  "1\t0\t1\t\"John Smith\"\tm",
  "0\t0\t1\t\"Paul Lin\"\tm",
  "0\t1\t0\t\"Jan Doe\"\tf",
  "0\t0\t.\t\"Julie McDonald\"\tf"
)

test_that("dimport: manual example 1 shows tabs and imports tab-separated data", {
  res <- run_manual_example(
    c(
      "type example1.raw, showtabs",
      "import delimited a b c name gender using example1",
      "describe",
      "list, noobs"
    ),
    files = list("example1.raw" = example1_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1<T>0<T>1<T>John Smith<T>m")
  expect_manual_output_match(res, "0<T>0<T>1<T>Paul Lin<T>m")
  expect_manual_output_match(res, "0<T>1<T>0<T>Jan Doe<T>f")
  expect_manual_output_match(res, "0<T>0<T>\\.<T>Julie McDonald<T>f")
  expect_manual_output_match(res, "5\\s+vars,\\s+4\\s+obs|Observations:\\s+4")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "John Smith")
  expect_manual_output_match(res, "Julie McDonald")
})

test_that("dimport: manual example 2 imports comma-separated data with headings", {
  res <- run_manual_example(
    c(
      "import delimited using example2",
      "describe",
      "list, noobs"
    ),
    files = list("example2.raw" = example2_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "5\\s+vars,\\s+4\\s+obs|Observations:\\s+4")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "1\\s+0\\s+1\\s+John Smith\\s+m")
  expect_manual_output_match(res, "0\\s+1\\s+0\\s+Jan Doe\\s+f")
  expect_manual_output_match(res, "0\\s+0\\s+\\.\\s+Julie McDonald\\s+f")
})

test_that("dimport: manual example 3 reads quoted tab-separated strings", {
  res <- run_manual_example(
    c(
      "type example3.raw, showtabs",
      "infile byte (a b c) str15 name str1 gender using example3",
      "describe",
      "list, noobs"
    ),
    files = list("example3.raw" = example3_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1<T>0<T>1<T>\"John Smith\"<T>m")
  expect_manual_output_match(res, "name\\s+str15\\s+%15s")
  expect_manual_output_match(res, "gender\\s+str1\\s+%1s")
  expect_manual_output_match(res, "1\\s+0\\s+1\\s+John Smith\\s+m")
  expect_manual_output_match(res, "0\\s+0\\s+\\.\\s+Julie McDonald\\s+f")
})

test_that("dimport: manual example 3 import delimited variant strips quotes", {
  res <- run_manual_example(
    c(
      "import delimited a b c name gender using example3",
      "list, noobs"
    ),
    files = list("example3.raw" = example3_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "John Smith")
  expect_manual_output_match(res, "Julie McDonald")
})

test_that("dimport: R oracle confirms the example raw files parse as documented", {
  df1 <- read.delim(text = paste(example1_raw, collapse = "\n"),
                    header = FALSE, sep = "\t", na.strings = ".",
                    col.names = c("a", "b", "c", "name", "gender"))
  expect_equal(nrow(df1), 4L)
  expect_equal(df1$name, c("John Smith", "Paul Lin", "Jan Doe", "Julie McDonald"))
  df2 <- read.csv(text = paste(example2_raw, collapse = "\n"),
                  na.strings = "")
  expect_equal(names(df2), c("a", "b", "c", "name", "gender"))
  expect_true(is.na(df2$c[4]))
  df3 <- read.delim(text = gsub("\"", "", paste(example3_raw, collapse = "\n")),
                    header = FALSE, sep = "\t", na.strings = ".",
                    col.names = c("a", "b", "c", "name", "gender"))
  expect_equal(df3$name, c("John Smith", "Paul Lin", "Jan Doe", "Julie McDonald"))
})
