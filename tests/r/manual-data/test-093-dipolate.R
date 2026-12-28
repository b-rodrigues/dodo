# Stata 19 Data Management Reference Manual — ipolate
# https://www.stata.com/manuals/dipolate.pdf
#
# Example 1:
#   use "ipolxmpl1.dta"
#   list, sep(0)
#   ipolate y x, gen(y1)
#   ipolate y x, gen(y2) epolate
#   list, sep(0)
#
# Example 2:
#   use "ipolxmpl2.dta", clear
#   by magazine: ipolate circ year, gen(icirc)

test_that("dipolate: manual example 1 interpolates and extrapolates y on x", {
  res <- run_manual_example(
    c(
      "use \"ipolxmpl1.dta\"",
      "list, sep(0)",
      "ipolate y x, gen(y1)",
      "ipolate y x, gen(y2) epolate",
      "list, sep(0)",
      "display \"Y1_1=\" y1[1]",
      "display \"Y1_3=\" y1[3]",
      "display \"Y2_1=\" y2[1]"
    ),
    data = c("ipolxmpl1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(1 missing value generated\\)")
  expect_manual_output_match(res, "1\\.\\s+0\\s+\\.\\s+\\.\\s+0\\s*$")
  expect_manual_output_match(res, "3\\.\\s+1\\.5\\s+\\.\\s+4\\.5\\s+4\\.5\\s*$")
  expect_manual_output_match(res, "5\\.\\s+3\\s+\\.\\s+12\\s+12\\s*$")
  expect_manual_output_match(res, "6\\.\\s+3\\.5\\s+\\.\\s+15\\s+15\\s*$")
  expect_equal(manual_num(res, "Y1_1"), NA_real_)
  expect_equal(manual_num(res, "Y1_3"), 4.5)
  expect_equal(manual_num(res, "Y2_1"), 0)
})

test_that("dipolate: manual example 2 interpolates within magazine groups", {
  res <- run_manual_example(
    c(
      "use \"ipolxmpl2.dta\", clear",
      "count if missing(circ)",
      "display \"NBEFORE=\" r(N)",
      "by magazine: ipolate circ year, gen(icirc)",
      "count if missing(icirc)",
      "display \"NMISS=\" r(N)",
      "sort magazine year"
    ),
    data = c("ipolxmpl2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "NBEFORE"), 30)
  expect_identical(manual_num(res, "NMISS"), 0)
})

test_that("dipolate: R oracle reproduces the manual example 1 data", {
  d <- manual_read_df("ipolxmpl1")
  expect_equal(d$x, c(0, 1, 1.5, 2, 3, 3.5, 4))
  expect_equal(d$y, c(NA, 3, NA, 6, NA, NA, 18))
  expect_equal(approx(d$x, d$y, xout = c(1.5, 3, 3.5), rule = 1)$y,
               c(4.5, 12, 15))
})
