# Stata 19 Functions Reference Manual - collatorlocale(loc,type)
test_that("fn collatorlocale: canonicalized locale", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + collatorlocale(\"en us texas\", 0) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "en_US_TEXAS")
})

