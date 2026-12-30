# Manual entries: [SP] spgenerate — Generate a variable equal to a spatial lag
#                 [SP] spdistance — Compute the distance between two points
# URLs: https://www.stata.com/manuals/spspgenerate.pdf
#       https://www.stata.com/manuals/spspdistance.pdf

test_that("spgenerate computes spatial lags and spdistance computes pairwise distances", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
spgenerate w_hrate = W*hrate
quietly summarize w_hrate
display "N=" r(N)
display "MEAN=" %18.12f r(mean)
display "SD=" %18.12f r(sd)
display "MIN=" %18.12f r(min)
display "MAX=" %18.12f r(max)
spdistance 876 921
display "DIST=" %18.12f r(distance)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "N"), "1412")
  expect_manual_num_approx(res, "MEAN", 8.349821070625, tol = 1e-9)
  expect_manual_num_approx(res, "SD", 4.394657792751, tol = 1e-9)
  expect_manual_num_approx(res, "MIN", 0.186117325684, tol = 1e-9)
  expect_manual_num_approx(res, "MAX", 29.390619056317, tol = 1e-9)

  expect_manual_output_match(res, "planar coordinates")
  expect_manual_output_match(res, "distance\\s+0\\.2457091071 planar units")
  expect_manual_num_approx(res, "DIST", 0.245709107104, tol = 1e-12)
})
