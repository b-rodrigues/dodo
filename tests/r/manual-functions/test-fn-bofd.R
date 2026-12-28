# Stata 19 Functions Reference Manual - bofd(cal,ed)
test_that("fn bofd: bofd using a simple business calendar", {
  res <- run_manual_example(
    c(
      "display \"RESULT=\" + strofreal(bofd(\"mycal\", 3), \"%21.17g\")",
      "display \"OMITTED=\" + strofreal(bofd(\"mycal\", 1), \"%21.17g\")"
    ),
    files = list("mycal.stbcal" = c(
      "version 19",
      "dateformat dmy",
      "range 01jan1960 31dec1960",
      "centerdate 01jan1960",
      "omit dayofweek (Sa Su)"
    ))
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  # 01jan1960 (Fri) = 0, 02jan1960 (Sat) = omitted (.), 04jan1960 (Mon) = 1.
  expect_fn_number(res, 1)
  expect_fn_missing(res, tag = "OMITTED")
})

