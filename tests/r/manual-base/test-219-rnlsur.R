# Stata 19 Base Reference Manual — nlsur
# https://www.stata.com/manuals/rnlsur.pdf
#
#   use "petridish.dta"

test_that("nlsur: manual example output", {
  res <- run_manual_example(
    c(
      'use "petridish.dta", clear',
      "nlsur (p1 = {b1}*{b2}^t) (p2 = {g1}*{g2}^t)"
    ),
    data = c("petridish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(obs = 25\\)")
  expect_manual_output_match(res, "p1\\s+25\\s+2\\s+\\.4337019\\s+0\\.9734\\*")
  expect_manual_output_match(res, "p2\\s+25\\s+2\\s+\\.3783479\\s+0\\.9776\\*")
  expect_manual_output_match(res, "/b1\\s+\\.3926631\\s+\\.064203")
  # Approx (1e-6): last-digit NLSUR rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*/b2\\s+", c(1.119593, 0.0088999), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*/g1\\s+", c(0.5090441, 0.0669495), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*/g2\\s+", c(1.102315, 0.0072183), tol = 1e-5)
})

