# Stata 19 Functions Reference Manual - collatorversion(loc)
test_that("fn collatorversion: collator version contains digits", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(cond(ustrregexm(collatorversion(\"en\"), \"[0-9]+\"), 1, 0), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1)
})

