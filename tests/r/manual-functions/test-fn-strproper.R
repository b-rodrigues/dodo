# Stata 19 Functions Reference Manual - strproper(s)
test_that("fn strproper: titlecase ASCII", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + strproper(\"mR. joHn a. sMitH\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, "Mr. John A. Smith")
})

