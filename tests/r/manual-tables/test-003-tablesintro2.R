# Stata 19 Customizable Tables and Collected Results Reference Manual — Intro 2
# https://www.stata.com/manuals/tablesintro2.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . collect clear
#   . sort sex region
#   . collect: by sex region: summarize weight
#   . collect layout (sex) (region) (result[mean])
# Printed table:
#               NE    MW      S      W
#   Male      78.15 78.25 77.59 77.99
#   Female    65.50 66.50 67.17 66.12
# And transposed:
#   . collect layout (region) (sex) (result[mean])
#         Male Female
#   NE    78.15  65.50
#   MW    78.25  66.50
#   S     77.59  67.17
#   W     77.99  66.12

test_that("tablesintro2: collect by-group summary and two layouts", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "sort sex region",
      "collect: by sex region: summarize weight",
      "collect layout (sex) (region) (result[mean])",
      "collect layout (region) (sex) (result[mean])"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "NE\\s+MW\\s+S\\s+W")
  expect_manual_output_match(res, "Male\\s+78\\.15\\s+78\\.25\\s+77\\.59\\s+77\\.99")
  expect_manual_output_match(res, "Female\\s+65\\.50\\s+66\\.50\\s+67\\.17\\s+66\\.12")
  expect_manual_output_match(res, "NE\\s+78\\.15\\s+65\\.50")
  expect_manual_output_match(res, "MW\\s+78\\.25\\s+66\\.50")
  expect_manual_output_match(res, "S\\s+77\\.59\\s+67\\.17")
  expect_manual_output_match(res, "W\\s+77\\.99\\s+66\\.12")
})

test_that("tablesintro2: R oracle reproduces the by-group weight means", {
  d <- manual_read_df("nhanes2l")
  expect_equal(nrow(d), 10351L)
  sex <- c("Male", "Female")
  region <- c("NE", "MW", "S", "W")
  means <- matrix(NA_real_, nrow = 2, ncol = 4,
                  dimnames = list(sex, region))
  for (i in 1:2) {
    for (j in 1:4) {
      means[i, j] <- mean(d$weight[d$sex == i & d$region == j], na.rm = TRUE)
    }
  }
  expect_equal(unname(means),
               t(matrix(c(78.15295, 78.24791, 77.5923, 77.98812,
                          65.50096, 66.50488, 67.16907, 66.11902), nrow = 4)),
               tolerance = 5e-5)
  expect_equal(unname(t(means)),
               matrix(c(78.15295, 65.50096,
                        78.24791, 66.50488,
                        77.5923, 67.16907,
                        77.98812, 66.11902), ncol = 2, byrow = TRUE),
               tolerance = 5e-5)
})
