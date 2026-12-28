# Stata 19 Functions Reference Manual - fileread(f)
test_that("fn fileread: reads file contents", {
  res <- run_manual_example(
    c("display \"RESULT=[\" + fileread(\"data.txt\") + \"]\""),
    files_raw = list("data.txt" = charToRaw("hello")), data = character(0)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "hello")
})

