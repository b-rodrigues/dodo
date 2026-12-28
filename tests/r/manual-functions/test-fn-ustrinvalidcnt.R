# Stata 19 Functions Reference Manual - ustrinvalidcnt(s)
test_that("fn ustrinvalidcnt: count invalid UTF-8 sequences", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrinvalidcnt(\"médiane\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

