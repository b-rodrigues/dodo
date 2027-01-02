# Manual entry: [SP] spset — Declare data to be Sp spatial data
# URL: https://www.stata.com/manuals/spspset.pdf

test_that("spset reports the homicide1990 Sp setting and stores r() results", {
  code <- '
use homicide1990.dta, clear
spset
display "SPVER=" r(sp_ver)
display "SPID=" r(sp_id)
display "SPIDVAR=" r(sp_id_var)
display "SPSHP=" r(sp_shp_dta)
display "SPCX=" r(sp_cx)
display "SPCY=" r(sp_cy)
display "SPCS=" r(sp_coord_sys)
'
  res <- run_manual_example(code, data = "homicide1990.dta")
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Sp dataset: homicide1990\\.dta")
  expect_manual_output_match(res, "Linked shapefile: homicide1990_shp\\.dta")
  expect_manual_output_match(res, "Data: Cross sectional")
  expect_manual_output_match(res, "Spatial-unit ID: _ID")
  expect_manual_output_match(res, "Coordinates: _CY, _CX \\(planar\\)")

  expect_equal(manual_tag(res, "SPVER"), "1")
  expect_equal(manual_tag(res, "SPID"), "_ID")
  expect_equal(manual_tag(res, "SPSHP"), "homicide1990_shp.dta")
  expect_equal(manual_tag(res, "SPCX"), "_CX")
  expect_equal(manual_tag(res, "SPCY"), "_CY")
  expect_equal(manual_tag(res, "SPCS"), "planar")
})

test_that("spset errors with r(459) when data are not spset", {
  code <- '
clear
set obs 2
gen x = _n
capture noisily spset
display "RC=" _rc
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "RC"), "459")
})
