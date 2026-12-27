# Stata 19 Functions Reference Manual - strupper(s)
test_that("fn strupper: uppercase ASCII", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strupper(\"this\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "THIS")
})

