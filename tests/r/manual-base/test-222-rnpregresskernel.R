# Stata 19 Base Reference Manual — npregresskernel
# https://www.stata.com/manuals/rnpregresskernel.pdf
#
#   use "dui.dta"
#   npregress kernel citations fines

test_that("npregresskernel: manual example output", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress kernel citations fines"
    )
    , data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Local-linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+500")
})

