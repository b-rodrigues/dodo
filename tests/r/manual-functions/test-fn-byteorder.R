# Stata 19 Functions Reference Manual - byteorder()
test_that("fn byteorder: byte order of machine", {
  res <- run_manual_example(c(
    "display \"RESULT=\" + strofreal(byteorder(), \"%21.17g\")"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, if (.Platform$endian == "little") 2 else 1)
})

