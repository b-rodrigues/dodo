# Stata 19 Functions Reference Manual - ustrto(s,enc,mode)
test_that("fn ustrto: convert Unicode to encoding", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrto(\"café\", \"ascii\", 2) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, iconv("café", from = "UTF-8", to = "ASCII", sub = ""))
})

