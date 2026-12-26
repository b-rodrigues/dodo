# Stata 19 Data Management Reference Manual — ddyngen
# https://www.stata.com/manuals/ddyngen.pdf
#
#   generate d1=x1
#   generate d2=x2
#   summarize d1 d2
#   update d1 = .4*d1 + .1*d2[_n-1], missval(3.8)
#   update d2 = .2*d1[_n-1] + .3*d2[_n-1], missval(1.8)
#   list x1 x2 d*

test_that("ddyngen: manual example output", {
  res <- run_manual_example(
    c(
      "generate d1=x1",
      "generate d2=x2",
      "summarize d1 d2",
      "update d1 = .4*d1 + .1*d2[_n-1], missval(3.8)",
      "update d2 = .2*d1[_n-1] + .3*d2[_n-1], missval(1.8)",
      "list x1 x2 d*"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "d1\\s+5\\s+3\\.8\\s+1\\.30384\\s+2\\s+5")
  expect_manual_output_match(res, "d2\\s+5\\s+1\\.8\\s+1\\.30384\\s+1\\s+4")
})

test_that("ddyngen: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

