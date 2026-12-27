# Stata 19 Data Management Reference Manual — hexdump
# https://www.stata.com/manuals/dhexdump.pdf
#
# Remarks and examples use myfile.raw containing nine 29-character lines:
#   Datsun 210     4589  35  5  1
#   VW Scirocco    6850  25  4  1
#   ...
#   BMW 320i       9735  25  4  1
#   . hexdump myfile.raw
#   . hexdump myfile.raw, analyze
# (The manual's 4.5 MB bigfile.raw/badfile.raw illustrations are not
# reproduced as test fixtures; the dump and analyze options are exercised
# against the manual's complete myfile.raw.)

hexdump_lines <- c(
  "Datsun 210     4589  35  5  1",
  "VW Scirocco    6850  25  4  1",
  "Merc. Bobcat   3829  22  4  0",
  "Buick Regal    5189  20  3  0",
  "VW Diesel      5397  41  5  1",
  "Pont. Phoenix  4424  19  .  0",
  "Merc. Zephyr   3291  20  3  0",
  "Olds Starfire  4195  24  1  0",
  "BMW 320i       9735  25  4  1"
)
hexdump_raw <- charToRaw(paste0(paste(hexdump_lines, collapse = "\n"), "\n"))

test_that("dhexdump: manual example dumps myfile.raw", {
  res <- run_manual_example(
    c("hexdump myfile.raw"),
    files_raw = list(myfile.raw = hexdump_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "hex representation\\s+character")
  expect_manual_output_match(res, "address\\s+0 1\\s+2 3 4 5 6 7 8 9 a b\\s+c d\\s+e f\\s+0123456789abcdef")
  expect_manual_output_match(res, "\\b0\\s+4461 7473 756e 2032 3130 2020 2020 2034\\s+Datsun 210\\s+4")
  expect_manual_output_match(res, "\\b10\\s+3538 3920 2033 3520 2035 2020 310a 5657\\s+589\\s+35\\s+5\\s+1\\.VW")
  expect_manual_output_match(res, "\\b100\\s+3733 3520 2032 3520 2034 2020 310a\\s+735\\s+25\\s+4\\s+1\\.")
})

test_that("dhexdump: manual example analyze summarizes myfile.raw", {
  res <- run_manual_example(
    c("hexdump myfile.raw, analyze"),
    files_raw = list(myfile.raw = hexdump_raw)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\\\n by itself \\(Unix\\)\\s+9")
  expect_manual_output_match(res, "\\[blank\\]\\s+99")
  expect_manual_output_match(res, "minimum\\s+29")
  expect_manual_output_match(res, "maximum\\s+29")
  expect_manual_output_match(res, "Number of lines\\s+9")
  expect_manual_output_match(res, "EOL at EOF\\?\\s+yes")
  expect_manual_output_match(res, "A-Z\\s+20")
  expect_manual_output_match(res, "a-z\\s+61")
  expect_manual_output_match(res, "0-9\\s+77")
  expect_manual_output_match(res, "Special \\(!@#\\$ etc\\.\\)\\s+4")
  expect_manual_output_match(res, "Total\\s+270")
  expect_manual_output_match(res, "File format\\s+ASCII")
  expect_manual_output_match(res, "Observed were:")
})

test_that("dhexdump: R oracle checks the myfile.raw byte composition", {
  raw <- hexdump_raw
  expect_equal(length(raw), 270L)
  txt <- rawToChar(raw)
  lines <- strsplit(sub("\\n$", "", txt), "\n", fixed = TRUE)[[1]]
  expect_equal(length(lines), 9L)
  expect_equal(nchar(lines), rep(29L, 9L))
  expect_equal(sum(strsplit(txt, "")[[1]] == " "), 99L)
  expect_equal(sum(strsplit(txt, "")[[1]] == "\n"), 9L)
})
