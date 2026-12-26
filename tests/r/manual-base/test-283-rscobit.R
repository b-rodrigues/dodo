# Stata 19 Base Reference Manual — scobit
# https://www.stata.com/manuals/rscobit.pdf
#
#   use "auto.dta"
#   keep make mpg weight foreign
#   describe
#   inspect foreign
#   scobit foreign mpg

test_that("scobit: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight foreign",
      "describe",
      "inspect foreign",
      "scobit foreign mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Skewed\\s+logistic\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  # Approx: last-digit MLE rounding on flat scobit likelihood vs Stata (per-column tolerances).
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(0.1813879, 0.2407362, 0.75, 0.451, -0.2904463, 0.6532222), tol = c(1e-6, 2e-5, 1e-3, 1e-4, 5e-5, 5e-5))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-4.274883, 1.399305, -3.06, 0.002, -7.017471, -1.532295), tol = c(1e-5, 1e-5, 0.02, 1e-4, 2e-5, 2e-5))
  expect_manual_row_approx(res, "^\\s*alpha\\s+", c(0.6407983, 2.486224, 0.0003193, 1286.133), tol = c(1e-5, 5e-4, 1e-6, 1.0))
})

