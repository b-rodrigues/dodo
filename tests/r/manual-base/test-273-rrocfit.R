# Stata 19 Base Reference Manual — rocfit
# https://www.stata.com/manuals/rrocfit.pdf
#
#   use "hanley.dta"
#   rocfit disease rating

test_that("rocfit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hanley.dta\"",
      "rocfit disease rating"
    )
    , data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Binormal\\s+model\\s+of\\s+disease\\s+on\\s+rating\\s+Number\\s+of\\s+obs\\s+=\\s+109")
  expect_manual_output_match(res, "intercept\\s+1\\.656782\\s+0\\.310456\\s+5\\.34\\s+0\\.000\\s+1\\.048300\\s+2\\.265265")
})

