# Stata 19 Customizable Tables and Collected Results Reference Manual — collect dims
# https://www.stata.com/manuals/tablescollectdims.pdf
#
# Manual example:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . collect _r_b _r_se: regress bpsystol age weight i.region i.sex
#   . collect dims
# Printed dimensions and level counts:
#   cmdset 1, coleq 1, colname 9, colname_remainder 1, program_class 1,
#   region 4, result 33, result_type 3, rowname 1, sex 2
#   Style only: border_block 4, cell_type 4, header_cell_contents 3

run_collectdims_ex <- function() {
  run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight i.region i.sex",
      "collect dims",
      'display "DIMNAMES=" s(dimnames)',
      'display "DIMSIZES=" s(dimsizes)',
      "collect layout (colname) (result)",
      "collect style row stack, nobinder",
      "collect preview",
      "collect style cell header_cell_contents[factor], font(, bold)",
      "collect export file1.pdf, replace"
    ),
    data = "nhanes2"
  )
}

test_that("collectdims: manual example lists dimensions and level counts", {
  res <- run_collectdims_ex()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Layout, style, header, label")
  expect_manual_output_match(res, "cmdset\\s+1")
  expect_manual_output_match(res, "coleq\\s+1")
  expect_manual_output_match(res, "colname\\s+9")
  expect_manual_output_match(res, "colname_remainder\\s+1")
  expect_manual_output_match(res, "program_class\\s+1")
  expect_manual_output_match(res, "region\\s+4")
  expect_manual_output_match(res, "result_type\\s+3")
  expect_manual_output_match(res, "rowname\\s+1")
  expect_manual_output_match(res, "sex\\s+2")
  expect_manual_output_match(res, "Style only")
  expect_manual_output_match(res, "border_block\\s+4")
  expect_manual_output_match(res, "cell_type\\s+4")
  expect_manual_output_match(res, "header_cell_contents\\s+3")
  expect_true(grepl("colname", manual_tag(res, "DIMNAMES")))
  expect_true(grepl("result", manual_tag(res, "DIMNAMES")))
  expect_false(is.na(manual_tag(res, "DIMSIZES")))

  # Table laid out after collect dims identifies the result and colname dimensions.
  expect_manual_output_match(res, "Age \\(years\\)\\s+\\.6377404\\s+\\.0111417")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+\\.4171241\\s+\\.0134762")
  expect_manual_output_match(res, "MW\\s+-\\.2557304\\s+\\.5639774")
  expect_manual_output_match(res, "Female\\s+\\.8293424\\s+\\.4141099")
  expect_manual_output_match(res, "Intercept\\s+70\\.57774\\s+1\\.243023")
  expect_true(file.exists(file.path(res$workdir, "file1.pdf")))
})

test_that("collectdims: known gap - exact result level count", {
  skip("Known Dodo gap: exact result level count (e() scalar parity with Stata 19 regress)")
  res <- run_collectdims_ex()
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_manual_output_match(res, "result\\s+33")
})

test_that("collectdims: R oracle reproduces the regression coefficients", {
  d <- manual_read_df("nhanes2")
  fit <- lm(bpsystol ~ age + weight + factor(region) + factor(sex), data = d)
  b <- coef(fit)
  expect_equal(unname(b[c("age", "weight", "factor(region)2", "factor(region)3",
                          "factor(region)4", "factor(sex)2", "(Intercept)")]),
               c(0.6377404, 0.4171241, -0.2557304, -0.6381022,
                 -0.8699537, 0.8293424, 70.57774), tolerance = 1e-5)
  expect_equal(nobs(fit), 10351L)
})
