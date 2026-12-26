# Stata 19 Base Reference Manual — slogitpostestimation
# https://www.stata.com/manuals/rslogitpostestimation.pdf
#
#   use "sysdsn1.dta"
#   slogit insure age male nonwhite i.site, dim(1) base(1) nolog
#   predict pIndemnity pPrepaid pUninsure, p
#   list pIndemnity pPrepaid pUninsure insure in 1/10

test_that("slogitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "slogit insure age male nonwhite i.site, dim(1) base(1) nolog",
      "predict pIndemnity pPrepaid pUninsure, p",
      "list pIndemnity pPrepaid pUninsure insure in 1/10"
    )
    , data = c("sysdsn1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx (1e-6): last-digit predicted probability rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*1\\.\\s+", c(0.5419344, 0.3754875, 0.0825782), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*2\\.\\s+", c(0.4359638, 0.496328, 0.0677081), tol = 1e-6)
  expect_manual_output_match(res, "5\\.\\s+\\.4655651\\s+\\.4625064\\s+\\.0719285\\s+\\.")
  expect_manual_row_approx(res, "^\\s*9\\.\\s+", c(0.4867758, 0.4383018, 0.0749225), tol = 1e-6)
  expect_manual_output_match(res, "10\\.\\s+\\.5823668\\s+\\.3295802\\s+\\.0880531\\s+Prepaid")
})

