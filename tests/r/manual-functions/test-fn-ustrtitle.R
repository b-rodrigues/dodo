# Stata 19 Functions Reference Manual - ustrtitle(s,loc)
test_that("fn ustrtitle: Unicode titlecase", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrtitle(\"vous êtes\", \"fr\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_trans_totitle("vous êtes", locale = "fr"))
})

