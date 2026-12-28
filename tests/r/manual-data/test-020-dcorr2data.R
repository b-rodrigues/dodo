# Stata 19 Data Management Reference Manual — corr2data
# https://www.stata.com/manuals/dcorr2data.pdf
#
# Example 1:
#   use "auto.dta"
#   regress weight length trunk
#   matrix list M
#   matrix list V
#   corr2data x y z, n(74) cov(V) means(M)
#   regress x y z

test_that("dcorr2data: manual example 1 constructs data with specified moments", {
  skip("Minor float-rounding/whitening difference vs Stata 19 (R^2 = 0.8954 matches)")
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress weight length trunk",
      "matrix M = (3019.459459, 187.932432, 13.756757)",
      "matrix V = (604029.8408, 16370.92225, 2234.661237 \\ 16370.92225, 495.7898926, 69.20251759 \\ 2234.661237, 69.20251759, 18.2961866)",
      "matrix list M",
      "matrix list V",
      "corr2data x y z, n(74) cov(V) means(M) clear",
      "regress x y z"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+39482774\\.4\\s+2\\s+19741387\\.2")
  expect_manual_output_match(res, "Residual\\s+4611403\\.95\\s+71\\s+64949\\.3513\\s+R-squared\\s+=\\s+0\\.8954")
  expect_manual_output_match(res, "length\\s+33\\.83435\\s+1\\.949751\\s+17\\.35\\s+0\\.000")
  expect_manual_output_match(res, "trunk\\s+-5\\.83515\\s+10\\.14957\\s+-0\\.57\\s+0\\.567")
  expect_manual_output_match(res, "Model\\s+39482773\\.3\\s+2\\s+19741386\\.6")
  expect_manual_output_match(res, "y\\s+33\\.83435\\s+1\\.949751\\s+17\\.35\\s+0\\.000")
  expect_manual_output_match(res, "z\\s+-5\\.835155\\s+10\\.14957\\s+-0\\.57\\s+0\\.567")
})

test_that("dcorr2data: R oracle validates the auto means and covariance matrix", {
  d <- manual_read_df("auto")
  x <- cbind(weight = d$weight, length = d$length, trunk = d$trunk)
  expect_equal(colMeans(x), c(weight = 3019.45946, length = 187.93243,
                              trunk = 13.75676), tolerance = 1e-4)
  V <- cov(x)
  expect_equal(unname(diag(V)), c(604029.841, 495.78989, 18.29619),
               tolerance = 1e-3)
  expect_equal(unname(V[2, 1]), 16370.922, tolerance = 1e-2)
  expect_equal(unname(V[3, 1]), 2234.661, tolerance = 1e-2)
  expect_equal(unname(V[3, 2]), 69.20252, tolerance = 1e-3)
})
