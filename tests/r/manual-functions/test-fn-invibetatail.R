# Stata 19 Functions Reference Manual - invibetatail(a,b,p)
test_that("fn invibetatail: inverse beta upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invibetatail(2, 3, 0.4), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qbeta(0.4, 2, 3, lower.tail = FALSE))
})

