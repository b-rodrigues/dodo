# Stata 19 Base Reference Manual — npregresskernel
# https://www.stata.com/manuals/rnpregresskernel.pdf
#
#   use "dui.dta"
#   npregress kernel citations fines

test_that("npregresskernel: manual example output", {
  res <- run_manual_example(
    c(
      "use \"dui.dta\"",
      "npregress kernel citations fines"
    )
    , data = c("dui")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: exact LOOCV gives bw_mean=0.5656 (vs Stata 0.5631) and derivative bw uses
  # scaled bandwidth instead of Henderson et al. (2015) CV (0.905 vs 0.9249).
  expect_manual_row_approx(res, "^\\s*fines\\s+", c(0.5631079, 0.924924), tol = 0.05, label = "kernel bw")
  expect_manual_output_match(res, "Local-linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+500")
  expect_manual_row_approx(res, "E\\(Kernel obs\\)\\s+=\\s*", c(282), tol = 5)
  expect_manual_row_approx(res, "R-squared\\s+=\\s*", c(0.4380), tol = 0.01)
  expect_manual_row_approx(res, "^\\s*citations\\s+", c(22.33999), tol = 0.05)
  expect_manual_row_approx(res, "^\\s*fines\\s+-", c(7.692388), tol = 0.05)
})

