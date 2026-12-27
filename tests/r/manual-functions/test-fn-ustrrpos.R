# Stata 19 Functions Reference Manual - ustrrpos(s1,s2,n)
test_that("fn ustrrpos: last Unicode position of substring", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(ustrrpos(\"enchanté\", \"n\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 6)
})

