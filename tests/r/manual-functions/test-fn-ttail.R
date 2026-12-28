# Stata 19 Functions Reference Manual - ttail(df,t)
test_that("fn ttail: Student t upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ttail(5, 1.5), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, pt(1.5, 5, lower.tail = FALSE))
})

