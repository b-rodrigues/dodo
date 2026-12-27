# Stata 19 Functions Reference Manual - udsubstr(s,n1,n2)
test_that("fn udsubstr: Unicode substring by display columns", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + udsubstr(\"médiane\", 2, 3) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stata_udsubstr("médiane", 2, 3))
})

