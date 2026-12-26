# Stata 19 Base Reference Manual — roctab
# https://www.stata.com/manuals/rroctab.pdf
#
#   use "hanley.dta"
#   list disease rating in 1/9
#   roctab disease rating, table graph summary
#   roctab disease rating, detail
#   roctab disease rating, bamber
#   roctab disease rating, hanley binomial

test_that("roctab: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hanley.dta\"",
      "list disease rating in 1/9",
      "roctab disease rating, table graph summary",
      "roctab disease rating, detail",
      "roctab disease rating, bamber",
      "roctab disease rating, hanley binomial"
    )
    , data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "subject\\s+1\\s+2\\s+3\\s+4\\s+5\\s+Total")
})

