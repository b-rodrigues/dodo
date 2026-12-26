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
  expect_manual_output_match(res, "1\\.\\s+\\.5419344\\s+\\.3754875\\s+\\.0825782\\s+Indemnity")
  expect_manual_output_match(res, "2\\.\\s+\\.4359638\\s+\\.496328\\s+\\.0677081\\s+Prepaid")
  expect_manual_output_match(res, "5\\.\\s+\\.4655651\\s+\\.4625064\\s+\\.0719285\\s+\\.")
  expect_manual_output_match(res, "9\\.\\s+\\.4867758\\s+\\.4383018\\s+\\.0749225\\s+Uninsure")
  expect_manual_output_match(res, "10\\.\\s+\\.5823668\\s+\\.3295802\\s+\\.0880531\\s+Prepaid")
})

