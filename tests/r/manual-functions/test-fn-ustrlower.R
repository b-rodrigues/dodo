# Stata 19 Functions Reference Manual - ustrlower(s,loc)
test_that("fn ustrlower: Unicode lowercase", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrlower(\"MÉDIANE\", \"fr\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_trans_tolower("MÉDIANE"))
})

