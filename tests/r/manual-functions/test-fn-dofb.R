# Stata 19 Functions Reference Manual - dofb(eb,"cal")
test_that("fn dofb: dofb using a simple business calendar", {
  res <- run_manual_example(
    c("display \"RESULT=\" + strofreal(dofb(0, \"mycal\"), \"%21.17g\")"),
    files = list("mycal.stbcal" = c(
      "version 19",
      "dateformat dmy",
      "range 01jan1960 31dec1960",
      "centerdate 01jan1960"
    ))
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_number(res, 0)
})

