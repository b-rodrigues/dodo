# Stata 19 Functions Reference Manual - filereaderror(s)
test_that("fn filereaderror: no error reading existing file", {
  res <- run_manual_example(
    c("scalar s = fileread(\"data.txt\")",
      "display \"RESULT=\" + strofreal(filereaderror(s), \"%21.17g\")",
      "scalar m = fileread(\"missing_file.txt\")",
      "display \"ERR=\" + strofreal(filereaderror(m), \"%21.17g\")"),
    files_raw = list("data.txt" = charToRaw("hello")), data = character(0)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
  expect_fn_number(res, 601, tag = "ERR")
})

