# Stata 19 Base Reference Manual — loneway
# https://www.stata.com/manuals/rloneway.pdf
#
#   use "auto7.dta"
#   loneway mpg manufacturer_grp if nummake == 4

test_that("loneway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto7.dta\"",
      "loneway mpg manufacturer_grp if nummake == 4"
    )
    , data = c("auto7")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+36")
})

