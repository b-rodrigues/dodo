# Stata 19 Base Reference Manual — logistic
# https://www.stata.com/manuals/rlogistic.pdf
#
#   use "lbw.dta"
#   describe
#   logistic low age lwt i.race smoke ptl ht ui
#   generate age4 = age/4
#   logistic low age4 lwt i.race smoke ptl ht ui
#   logit

test_that("logistic: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lbw.dta\"",
      "describe",
      "logistic low age lwt i.race smoke ptl ht ui",
      "generate age4 = age/4",
      "logistic low age4 lwt i.race smoke ptl ht ui",
      "logit"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "age\\s+\\.9732636\\s+\\.0354759\\s+-0\\.74\\s+0\\.457\\s+\\.9061578\\s+1\\.045339")
  expect_manual_output_match(res, "lwt\\s+\\.9849634\\s+\\.0068217\\s+-2\\.19\\s+0\\.029\\s+\\.9716834\\s+\\.9984249")
  expect_manual_output_match(res, "Black\\s+3\\.534767\\s+1\\.860737\\s+2\\.40\\s+0\\.016\\s+1\\.259736\\s+9\\.918406")
})

