# Stata 19 Functions Reference Manual - frval(lvar,var)
test_that("fn frval: linked frame variable value", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate id = 1",
    "frame create f2",
    "frame f2: clear",
    "frame f2: set obs 1",
    "frame f2: generate id = 1",
    "frame f2: generate val = 10",
    "frlink 1:1 id, frame(f2) generate(linkf2)",
    "display \"RESULT=\" + strofreal(frval(linkf2, val), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 10)
})

