# Stata 19 Survival Analysis Reference Manual — snapspan
# https://www.stata.com/manuals/stsnapspan.pdf
#
# Executable syntax/behavior test for the documented snapshot-to-time-span
# conversion (`snapspan id time e, generate(time0) replace`).

test_that("ST manual 009 snapspan: converts snapshot records to time-span records", {
  res <- run_manual_example(
    c(
      'clear',
      'input id time x event',
      '1 10 2 0',
      '1 20 5 1',
      '2 5 1 0',
      '2 15 3 0',
      '2 30 4 1',
      'end',
      'snapspan id time event, generate(time0) replace',
      'list id time0 time x event, noobs sep(0)'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*1\\s+\\.\\s+10\\s+", c(2, 0), tol = 0, label = "id1 r1")
  expect_manual_row_approx(res, "^\\s*1\\s+10\\s+20\\s+", c(5, 1), tol = 0, label = "id1 r2")
  expect_manual_row_approx(res, "^\\s*2\\s+\\.\\s+5\\s+", c(1, 0), tol = 0, label = "id2 r1")
  expect_manual_row_approx(res, "^\\s*2\\s+5\\s+15\\s+", c(3, 0), tol = 0, label = "id2 r2")
  expect_manual_row_approx(res, "^\\s*2\\s+15\\s+30\\s+", c(4, 1), tol = 0, label = "id2 r3")
})
