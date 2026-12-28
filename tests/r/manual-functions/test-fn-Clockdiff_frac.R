# Stata 19 Functions Reference Manual - Clockdiff_frac(etC1,etC2,su)
test_that("fn Clockdiff_frac: etC datetime fractional difference", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(Clockdiff_frac(tC(31dec2016 23:59:00), tC(31dec2016 23:59:59), \"minute\"), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # Official Stata 19 manual example: 59 seconds out of a 61-second leap-second minute.
  expect_fn_number(res, 59 / 61, tol = 1e-10)
})

