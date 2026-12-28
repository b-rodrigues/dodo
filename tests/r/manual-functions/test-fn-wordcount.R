# Stata 19 Functions Reference Manual - wordcount(s)
test_that("fn wordcount: number of words in a string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(wordcount(\"hello brave new world\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, stata_wordcount("hello brave new world"))
})
