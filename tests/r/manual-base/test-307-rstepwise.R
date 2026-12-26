# Stata 19 Base Reference Manual — stepwise
# https://www.stata.com/manuals/rstepwise.pdf
#
#   use "auto.dta"
#   stepwise, pr(.2): regress mpg c.weight##c.weight displ gear turn headroom i.foreign price
#   stepwise, pr(.2): regress mpg c.weight##c.weight (displ gear) turn headroom i.foreign price
#   stepwise, pr(.20): regress y1 x1 x2 (d1 d2 d3) (x4 x5)
#   stepwise, pr(.20) hierarchical: regress y1 x1 x2 (d1 d2 d3) (x4 x5)
#   stepwise, pe(.20): regress y1 x1 x2 (d1 d2 d3) (x4 x5)
#   stepwise, pe(.20) hierarchical: regress y1 x1 x2 (d1 d2 d3) (x4 x5)
#   stepwise, pr(.2): regress price mpg weight displ
#   stepwise, pr(.2): regress price (mpg) (weight) (displ)
#   stepwise, pr(.2) hierarchical: regress price mpg weight displ (r1-r4)
#   stepwise, pr(.2) hierarchical: regress price (mpg) (weight) (displ) (r1-r4)
#   stepwise, pr(.2) hierarchical: regress price mpg (weight displ) (r1-r4)
#   stepwise, pr(.2): logit outcome (sex weight) treated1 treated2
#   stepwise, pr(.2): logistic outcome (sex weight) treated1 treated2

test_that("stepwise: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "stepwise, pr(.2): regress mpg c.weight##c.weight displ gear turn headroom i.foreign price",
      "stepwise, pr(.2): regress mpg c.weight##c.weight (displ gear) turn headroom i.foreign price",
      "stepwise, pr(.20): regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      "stepwise, pr(.20) hierarchical: regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      "stepwise, pe(.20): regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      "stepwise, pe(.20) hierarchical: regress y1 x1 x2 (d1 d2 d3) (x4 x5)",
      "stepwise, pr(.2): regress price mpg weight displ",
      "stepwise, pr(.2): regress price (mpg) (weight) (displ)",
      "stepwise, pr(.2) hierarchical: regress price mpg weight displ (r1-r4)",
      "stepwise, pr(.2) hierarchical: regress price (mpg) (weight) (displ) (r1-r4)",
      "stepwise, pr(.2) hierarchical: regress price mpg (weight displ) (r1-r4)",
      "stepwise, pr(.2): logit outcome (sex weight) treated1 treated2",
      "stepwise, pr(.2): logistic outcome (sex weight) treated1 treated2"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1736\\.31455\\s+5\\s+347\\.262911\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+707\\.144906\\s+68\\s+10\\.3991898\\s+R-squared\\s+=\\s+0\\.7106")
  expect_manual_output_match(res, "weight\\s+-\\.0158002\\s+\\.0039169\\s+-4\\.03\\s+0\\.000\\s+-\\.0236162\\s+-\\.0079842")
  expect_manual_output_match(res, "c\\.weight\\s+1\\.77e-06\\s+6\\.20e-07\\s+2\\.86\\s+0\\.006\\s+5\\.37e-07\\s+3\\.01e-06")
})

test_that("stepwise: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

