# Stata 19 Base Reference Manual — mprobitpostestimation
# https://www.stata.com/manuals/rmprobitpostestimation.pdf
#
# Example 1:
#   use "sysdsn1.dta"
#   mprobit insure age male nonwhite i.site
#   predict p1-p3
#   list p1-p3 insure in 1/10
#   drop p1-p3
#   predict p1-p3 if e(sample)

test_that("mprobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mprobit insure age male nonwhite i.site",
      "predict p1-p3",
      "list p1-p3 insure in 1/10",
      "drop p1-p3",
      "predict p1-p3 if e(sample)",
      "count if missing(p1, p2, p3)",
      'display "MISS_SAMPLE=" r(N)'
    ),
    data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option pr assumed; predicted probabilities")
  expect_manual_output_match(res, "1\\.\\s+\\.5961306\\s+\\.3741824\\s+\\.029687\\s+Indemnity")
  expect_manual_output_match(res, "2\\.\\s+\\.4719296\\s+\\.4972289\\s+\\.0308415\\s+Prepaid")
  expect_manual_output_match(res, "5\\.\\s+\\.5063069\\s+\\.4629773\\s+\\.0307158\\s+\\.")
  expect_manual_output_match(res, "10\\.\\s+\\.5734057\\s+\\.3316601\\s+\\.0949342\\s+Prepaid")
  expect_equal(manual_num(res, "MISS_SAMPLE"), 29)
})
