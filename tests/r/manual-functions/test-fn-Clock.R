# Stata 19 Functions Reference Manual - Clock(s1,s2[,Y])
test_that("fn Clock: etC datetime from string", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Clock(\"01jan2020 00:00:00\", \"DMYhms\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 1893456027000)
})

