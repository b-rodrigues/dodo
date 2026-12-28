# Stata 19 Functions Reference Manual - invlogistictail(p)
test_that("fn invlogistictail: inverse logistic upper tail", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(invlogistictail(0.25), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, qlogis(0.25, lower.tail = FALSE))
})

