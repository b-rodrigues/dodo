# Stata 19 Functions Reference Manual - s(name)
test_that("fn s: stored s-class result", {
  res <- run_manual_example(c(
    "program define myscls, sclass",
    "  sreturn local msg \"hello\"",
    "end",
    "myscls",
    "display \"RESULT=[\" + s(msg) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "hello")
})

