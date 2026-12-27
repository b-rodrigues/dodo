# Stata 19 Functions Reference Manual - udstrlen(s)
test_that("fn udstrlen: display columns of Unicode string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(udstrlen(\"médiane\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stringi::stri_width("médiane"))
})

