# Stata 19 Item Response Theory Reference Manual — estat report
# https://www.stata.com/manuals/irtestatreport.pdf
#
# Example 1: Sorting binary items after irt 2pl q1-q9 on masc1.dta
#   estat report, sort(b)
#   estat report, sort(b) byparm
#   estat report q3 q5 q8, sort(b) byparm blabel(Location)
# Plus post, sort(a, descending), alabel(), verbose, and r()/e() checks.

test_that("IRT manual 022 estat report: example 1 sorting, subsetting, labels, and post", {
  res <- run_manual_example(
    c(
      'use "masc1.dta", clear',
      "irt 2pl q1-q9",
      'display "S1_BEGIN"',
      "estat report, sort(b)",
      'display "S2_BEGIN"',
      "estat report, sort(b) byparm",
      'display "S3_BEGIN"',
      "estat report q3 q5 q8, sort(b) byparm blabel(Location)",
      'display "R_LEVEL=" %16.12g r(level)',
      "matrix list r(b)",
      'display "S4_BEGIN"',
      "estat report q3 q5 q8, sort(a, descending) byparm alabel(Slope) post",
      "matrix list e(b)",
      "test _b[q5:Slope] = _b[q3:Slope]"
    ),
    data = "masc1"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "S1_BEGIN", "S2_BEGIN")
  # Verify ascending difficulty order: q8, q3, q9, q1, q2, q4, q6, q5, q7
  order_items <- c("q8", "q3", "q9", "q1", "q2", "q4", "q6", "q5", "q7")
  pos <- vapply(order_items, function(nm) {
    hits <- grep(paste0("^\\s*", nm, "\\s*$"), s1$lines)
    if (length(hits) == 0L) NA_integer_ else hits[[1]]
  }, integer(1))
  expect_true(all(!is.na(pos)) && all(diff(pos) > 0),
              info = paste("estat report, sort(b) order wrong:", paste(pos, collapse = " "), "\n", s1$output))

  s2 <- manual_section(res, "S2_BEGIN", "S3_BEGIN")
  expect_manual_output_match(s2, "^\\s*Discrim\\s*$")
  expect_manual_output_match(s2, "^\\s*Diff\\s*$")
  disc_line <- grep("^\\s*Discrim\\s*$", s2$lines)[[1]]
  diff_line <- grep("^\\s*Diff\\s*$", s2$lines)[[1]]
  expect_lt(disc_line, diff_line)
  expect_manual_row_approx(s2, "^\\s*q8\\s+", c(1.399926, 0.233963, 5.98, 0.000), tol = 3e-3)
  expect_manual_row_approx(s2, "^\\s*q7\\s+", c(2.840278, 0.8717471, 3.26, 0.001), tol = 1e-2)

  s3 <- manual_section(res, "S3_BEGIN", "S4_BEGIN")
  expect_manual_output_match(s3, "^\\s*Location\\s*$")
  expect_manual_row_approx(s3, "^\\s*q8\\s+", c(-1.714416, 0.1925531, -8.90, 0.000), tol = 5e-3)
  expect_manual_row_approx(s3, "^\\s*q3\\s+", c(-1.70918, 0.242266, -7.05, 0.000), tol = 5e-3)
  expect_manual_row_approx(s3, "^\\s*q5\\s+", c(1.591164, 0.2325918, 6.84, 0.000), tol = 5e-3)
  expect_false(any(grepl("^\\s*q1\\s+", s3$lines)))
  expect_manual_num_approx(s3, "R_LEVEL", 95, tol = 0)

  s4 <- manual_section(res, "S4_BEGIN")
  expect_manual_output_match(s4, "^\\s*Slope\\s*$")
})
