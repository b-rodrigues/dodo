# Stata 19 Base Reference Manual — vce_option
# https://www.stata.com/manuals/rvce_option.pdf
#
#   use "auto.dta"
#   regress mpg turn trunk, vce(jackknife)
#   jackknife: regress mpg turn trunk
#   use "clogitid.dta"
#   jackknife, cluster(id): clogit y x1 x2, group(id)
#   clogit y x1 x2, group(id) vce(jackknife)
#   use "auto.dta"
#   regress mpg turn trunk, vce(bootstrap, nodots seed(123) rep(300) saving(bsreg))
#   bstat using bsreg

test_that("vce_option: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg turn trunk, vce(jackknife)",
      "jackknife: regress mpg turn trunk",
      "use \"clogitid.dta\"",
      "jackknife, cluster(id): clogit y x1 x2, group(id)",
      "clogit y x1 x2, group(id) vce(jackknife)",
      "use \"auto.dta\"",
      "regress mpg turn trunk, vce(bootstrap, nodots seed(123) rep(300) saving(bsreg))",
      "bstat using bsreg"
    )
    , data = c("clogitid")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  # Approx (1e-5): last-digit jackknife SE rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*turn\\s+", c(-0.7610113, 0.150726, -5.05, 0.000, -1.061408, -0.4606147), tol = 1e-5)
  expect_manual_output_match(res, "trunk\\s+-\\.3161825\\s+\\.1282326\\s+-2\\.47\\s+0\\.016\\s+-\\.5717498\\s+-\\.0606152")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(55.82001, 5.031107, 11.09, 0.000, 45.79303, 65.84699), tol = 1e-5)
})

