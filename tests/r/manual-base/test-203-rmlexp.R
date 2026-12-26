# Stata 19 Base Reference Manual — mlexp
# https://www.stata.com/manuals/rmlexp.pdf
#
#   use "cpswage.dta"

test_that("mlexp: manual example output", {
  res <- run_manual_example(
    c(
      "use \"cpswage.dta\""
    )
    , data = c("cpswage")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Log\\s+likelihood\\s+=\\s+-162808\\.55\\s+Number\\s+of\\s+obs\\s+=\\s+64,748")
})

