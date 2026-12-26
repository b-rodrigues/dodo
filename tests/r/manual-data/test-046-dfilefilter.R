# Stata 19 Data Management Reference Manual — filefilter
# https://www.stata.com/manuals/dfilefilter.pdf
#
# Remarks and examples:
#   filefilter macfile.txt winfile.txt, from(\M) to(\W) replace
#   filefilter auto1.csv auto2.csv, from(\LQ) to("left quote")
#   filefilter auto1.csv auto2.csv, from(\60h) to("left quote")
#   filefilter auto1.csv auto2.csv, from(\096d) to("left quote")
#   filefilter file1.txt file2.txt, from("\6BhText\100dText") to("")
#   filefilter ebcdicfile.txt asciifile.txt, ebcdic2ascii

filter_cases <- list(
  list(
    name = "classic mac EOL to windows EOL",
    cmd = "filefilter macfile.txt winfile.txt, from(\\M) to(\\W) replace",
    files_raw = list(macfile.txt = charToRaw("line1\rline2\r")),
    input = "macfile.txt", output = "winfile.txt",
    expected = charToRaw("line1\r\nline2\r\n")
  ),
  list(
    name = "hex 60 to left quote",
    cmd = "filefilter auto1.csv auto2.csv, from(\\60h) to(\"left quote\")",
    files_raw = list(auto1.csv = charToRaw("a`b`c")),
    input = "auto1.csv", output = "auto2.csv",
    expected = charToRaw("aleft quotebleft quotec")
  ),
  list(
    name = "decimal 096 to left quote",
    cmd = "filefilter auto1.csv auto2.csv, from(\\096d) to(\"left quote\")",
    files_raw = list(auto1.csv = charToRaw("x`y")),
    input = "auto1.csv", output = "auto2.csv",
    expected = charToRaw("xleft quotey")
  ),
  list(
    name = "remove byte pattern",
    cmd = "filefilter file1.txt file2.txt, from(\"\\6BhText\\100dText\") to(\"\")",
    files_raw = list(file1.txt = charToRaw("a kTextdText b")),
    input = "file1.txt", output = "file2.txt",
    expected = charToRaw("a  b")
  ),
  list(
    name = "ebcdic to ascii",
    cmd = "filefilter ebcdicfile.txt asciifile.txt, ebcdic2ascii",
    files_raw = list(ebcdicfile.txt = charToRaw(iconv("Hello", "ASCII", "EBCDIC-US"))),
    input = "ebcdicfile.txt", output = "asciifile.txt",
    expected = charToRaw("Hello")
  )
)

test_that("dfilefilter: manual examples filter files", {
  for (case in filter_cases) {
    res <- run_manual_example(case$cmd, files_raw = case$files_raw)
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L,
                     info = paste(case$name, "\n", res$output))
  }
})

test_that("dfilefilter: R oracle verifies the filtered file bytes", {
  for (case in filter_cases) {
    res <- run_manual_example(case$cmd, files_raw = case$files_raw)
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L, info = res$output)
    out_path <- file.path(res$workdir, case$output)
    expect_true(file.exists(out_path), info = case$name)
    if (!file.exists(out_path)) next
    out <- readBin(out_path, "raw", n = file.info(out_path)$size)
    expect_equal(out, case$expected, info = case$name)
  }
})
