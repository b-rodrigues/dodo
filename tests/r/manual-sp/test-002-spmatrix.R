# Manual entry: [SP] spmatrix create / spmatrix summarize
# URLs: https://www.stata.com/manuals/spspmatrixcreate.pdf
#       https://www.stata.com/manuals/spspmatrixsummarize.pdf

test_that("spmatrix create contiguity/idistance and summarize match Stata 19", {
  code <- '
use homicide1990.dta, clear
spset
spmatrix create contiguity W
spmatrix create idistance M
spmatrix summarize W
display "WN=" r(n)
display "WTYPE=" r(type)
display "WNORM=" r(normalization)
display "WMIN0=" %12.9f r(min0)
display "WMEAN=" %12.9f r(mean)
display "WMAX=" %12.9f r(max)
display "WNMIN=" r(n_min)
display "WNMEAN=" %12.9f r(n_mean)
display "WNMAX=" r(n_max)
spmatrix summarize M
display "MTYPE=" r(type)
display "MMIN0=" %12.9f r(min0)
display "MMEAN=" %12.9f r(mean)
display "MMAX=" %12.9f r(max)
'
  res <- run_manual_example(code, data = c("homicide1990.dta", "homicide1990_shp.dta"))
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Weighting matrix W")
  expect_manual_output_match(res, "Type\\s+contiguity")
  expect_manual_output_match(res, "Normalization\\s+spectral")
  expect_manual_output_match(res, "Dimension\\s+1412 x 1412")
  expect_manual_output_match(res, "Neighbors")

  expect_equal(manual_tag(res, "WN"), "1412")
  expect_equal(manual_tag(res, "WTYPE"), "contiguity")
  expect_equal(manual_tag(res, "WNORM"), "spectral")
  expect_manual_num_approx(res, "WMIN0", 0.1507103657, tol = 1e-9)
  expect_manual_num_approx(res, "WMEAN", 0.0006119899, tol = 1e-9)
  expect_manual_num_approx(res, "WMAX", 0.1507103657, tol = 1e-9)
  expect_equal(manual_tag(res, "WNMIN"), "1")
  expect_manual_num_approx(res, "WNMEAN", 5.7337110482, tol = 1e-8)
  expect_equal(manual_tag(res, "WNMAX"), "11")

  expect_equal(manual_tag(res, "MTYPE"), "idistance")
  expect_manual_num_approx(res, "MMIN0", 0.0001117286, tol = 1e-9)
  expect_manual_num_approx(res, "MMEAN", 0.0006630455, tol = 1e-9)
  expect_manual_num_approx(res, "MMAX", 0.4139429828, tol = 1e-9)
})
