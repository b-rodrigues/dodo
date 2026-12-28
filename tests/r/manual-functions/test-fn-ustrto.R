# Stata 19 Functions Reference Manual - ustrto(s,enc,mode)
test_that("fn ustrto: convert Unicode to encoding", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrto(\"café!\", \"ascii\", 2) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # mode = 2 skips unrepresentable characters ("caf!"), distinguishing it from mode = 3 stop ("caf").
  expect_fn_string(res, "caf!")
})

