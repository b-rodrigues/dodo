# Manual entry: https://www.stata.com/manuals/mimiestimatepostestimation.pdf
# Postestimation after mi estimate (Stata 19)

test_that("mi estimate postestimation: post, lincom, test, estimates store/restore", {
  res <- run_manual_example(c(
    "use mhouses1993s30, clear",
    "mi estimate, post saving(miest): regress price tax sqft age nfeatures ne custom corner",
    "estimates store m1",
    "test sqft tax",
    "display \"TF=\" %8.2f r(F)",
    "lincom _b[tax] - _b[sqft]",
    "display \"LC=\" %10.5f r(estimate)",
    "mi test sqft tax",
    "display \"MTF=\" %8.2f r(F)",
    "estimates restore m1",
    "display \"EM=\" e(M_mi)"
  ), data = "mhouses1993s30")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LC", 0.4649885, tol = 1e-4)
  expect_manual_num_approx(res, "MTF", 114.75, tol = 0.05)
  expect_manual_num_approx(res, "EM", 30, tol = 0)
})
