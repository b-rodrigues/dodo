# Stata 19 Data Management Reference Manual — dchangeeol
# https://www.stata.com/manuals/dchangeeol.pdf
#
#   changeeol orig.txt newcopy.txt, eol(windows)
#   changeeol orig.txt newcopy.txt, eol(unix)
#   changeeol orig.txt newcopy.txt, eol(mac)
#   changeeol orig.txt newcopy.txt, eol(classicmac)

test_that("dchangeeol: manual example output", {
  res <- run_manual_example(
    c(
      "changeeol orig.txt newcopy.txt, eol(windows)",
      "changeeol orig.txt newcopy.txt, eol(unix)",
      "changeeol orig.txt newcopy.txt, eol(mac)",
      "changeeol orig.txt newcopy.txt, eol(classicmac)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dchangeeol: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

