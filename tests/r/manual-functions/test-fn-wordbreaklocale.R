# Stata 19 Functions Reference Manual - wordbreaklocale(loc,type)
test_that("fn wordbreaklocale: most closely related locale", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + wordbreaklocale(\"en us texas\", 1) + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stata_wordbreaklocale("en us texas", 1))
})
