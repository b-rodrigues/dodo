# Stata 19 Multivariate Statistics Reference Manual — mvmca
# https://www.stata.com/manuals/mvmca.pdf
# Commands extracted faithfully from the manual examples (13 commands).

test_that("MV manual mvmca: examples", {
  res <- run_manual_example(
    c(
      "use \"issp93.dta\"",
      "describe",
      "mca A B",
      "ca A B, norm(standard)",
      "mca A-D, normalize(principal)",
      "mcaplot, overlay origin",
      "mcaplot, overlay xnegate origin ylabel(-1(.5)1.5) xlabel(-1.5(.5)1)",
      "mca A-D, method(indicator)",
      "mcaplot, overlay origin",
      "mca A-D, method(burt) noadjust points(A)",
      "mca A-D, method(joint) norm(principal) points(A)",
      "mcaplot, overlay origin",
      "mcaplot, overlay ynegate origin ylabel(-1(.5)1.5) xlabel(-1.5(.5)1)"
    ),
    data = c("issp93")
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Total inertia\\s*=", c(0.23775345), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Dim 1\\b", c(0.1686131, 70.92, 70.92), tol = 1e-2, occurrence = 1)
  expect_manual_row_approx(res, "^\\s*Dim 2\\b", c(0.0586785, 24.68, 95.60), tol = 1e-2, occurrence = 1)
})

