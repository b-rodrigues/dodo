# Stata 19 Data Management Reference Manual — egen
# https://www.stata.com/manuals/degen.pdf
#
# Example 1: Without the by prefix
#   use "egenxmpl.dta"
#   egen avg = mean(chol)
#   generate deviation = chol - avg
#
# Note: the manual calls the cholesterol variable chol, but the distributed
# r19 egenxmpl.dta names it cholesterol.  Use the dataset's actual variable so
# the example exercises egen rather than failing on a missing variable.

test_that("degen: manual example 1 creates a constant mean and deviations", {
  res <- run_manual_example(
    c(
      "use \"egenxmpl.dta\"",
      "egen avg = mean(cholesterol)",
      "generate deviation = cholesterol - avg",
      "display \"AVG=\" avg[1]",
      "summarize deviation"
    ),
    data = c("egenxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "400 observations, 3 variables")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean")
  expect_equal(manual_num(res, "AVG"), 194.86, tolerance = 1e-6)
  expect_manual_output_match(res, "deviation\\s+400\\s+[-0-9.]")
})

test_that("degen: R oracle computes the egenxmpl mean and deviations", {
  d <- manual_read_df("egenxmpl")
  expect_equal(nrow(d), 400L)
  expect_equal(ncol(d), 3L)
  expect_equal(names(d), c("gender", "race", "cholesterol"))
  expect_true("cholesterol" %in% names(d))
  avg <- mean(d$cholesterol)
  expect_equal(avg, 194.86, tolerance = 1e-8)
  dev <- d$cholesterol - avg
  expect_equal(mean(dev), 0, tolerance = 1e-10)
  expect_equal(sd(dev), sd(d$cholesterol), tolerance = 1e-10)
})
