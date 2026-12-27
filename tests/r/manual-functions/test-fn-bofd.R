# Stata 19 Functions Reference Manual - bofd(cal,ed)
test_that("fn bofd: bofd using a simple business calendar", {
  res <- run_manual_example(c(
    "bcal create mycal, from(01jan1960) to(31dec1960) replace",
    "display \"RESULT=\" + strofreal(bofd(\"mycal\", 0), \"%21.17g\")"  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

