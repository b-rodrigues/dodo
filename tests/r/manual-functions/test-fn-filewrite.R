# Stata 19 Functions Reference Manual - filewrite(f,s,r)
test_that("fn filewrite: writes string and returns byte count", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(filewrite(\"out.txt\", \"hello\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 5)
})

