# Stata 19 Customizable Tables and Collected Results Reference Manual — collect remap
# https://www.stata.com/manuals/tablescollectremap.pdf
#
# Manual example mirrors collect recode using remap:
#   . use https://www.stata-press.com/data/r19/nhanes2
#   . quietly table (result colname) (statcmd),
#       command(regress bpsystol age weight)
#       command(regress bpdiast age weight)
#       statistic(mean bpsystol bpdiast) nformat(%6.3f)
#   . collect style header statcmd, level(value)
#   . collect remap statcmd[3]=statcmd[1], fortags(var[bpsystol])
#   (1 items remapped in collection Table)
#   . collect remap statcmd[3]=statcmd[2], fortags(var[bpdiast])
#   (1 items remapped in collection Table)
#   . collect remap colname[bpsystol bpdiast] = colname[mean mean]
#   (2 items remapped in collection Table)
# Stored results: s(collection), s(k remapped).

test_that("collectremap: manual example remaps tags and prints the expected table", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly table (result colname) (statcmd), command(regress bpsystol age weight) command(regress bpdiast age weight) statistic(mean bpsystol bpdiast) nformat(%6.3f)",
      "collect style header statcmd, level(value)",
      "collect preview",
      "collect remap statcmd[3]=statcmd[1], fortags(var[bpsystol])",
      'display "K1=" s(k remapped)',
      'display "COLL=" s(collection)',
      "collect remap statcmd[3]=statcmd[2], fortags(var[bpdiast])",
      "collect preview",
      "collect remap colname[bpsystol bpdiast] = colname[mean mean]",
      "collect preview",
      'collect label levels statcmd 1 "Systolic BP" 2 "Diastolic BP", modify',
      "collect style header statcmd, level(label)",
      'collect label levels result mean "Mean of dependent variable" _r_b "Coefficients", modify',
      "collect style header colname[mean], level(hide)",
      "collect preview"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+2\\s+3")
  expect_manual_output_match(res, "Systolic blood pressure\\s+130\\.882")
  expect_manual_output_match(res, "Diastolic blood pressure\\s+81\\.715")
  expect_manual_output_match(res, "1 items remapped in collection Table")
  expect_equal(manual_tag(res, "K1"), "1")
  expect_equal(manual_tag(res, "COLL"), "Table")
  expect_manual_output_match(res, "2 items remapped in collection Table")
  expect_manual_output_match(res, "Systolic BP\\s+Diastolic BP")
  expect_manual_output_match(res, "Mean of dependent variable\\s+130\\.882\\s+81\\.715")
  expect_manual_output_match(res, "Coefficients")
  expect_manual_output_match(res, "Age \\(years\\)\\s+0\\.638\\s+0\\.188")
  expect_manual_output_match(res, "Weight \\(kg\\)\\s+0\\.407\\s+0\\.312")
  expect_manual_output_match(res, "Intercept\\s+71\\.271\\s+50\\.376")
})

test_that("collectremap: remap to a new dimension keeps existing level names", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly table (result colname) (statcmd), command(regress bpsystol age weight) command(regress bpdiast age weight) statistic(mean bpsystol bpdiast) nformat(%6.3f)",
      "collect style header statcmd, level(value)",
      "collect preview",
      "collect remap statcmd[3]=statcmd[1], fortags(var[bpsystol])",
      "collect remap statcmd[3]=statcmd[2], fortags(var[bpdiast])",
      'collect label levels statcmd 1 "Systolic BP" 2 "Diastolic BP", modify',
      "collect style header statcmd, level(label)",
      "collect preview",
      "collect remap colname[bpsystol bpdiast] = mycol",
      'display "K=" s(k remapped)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "2 items remapped in collection Table")
})

test_that("collectremap: remap to a new dimension replaces levels with mean", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly table (result colname) (statcmd), command(regress bpsystol age weight) command(regress bpdiast age weight) statistic(mean bpsystol bpdiast) nformat(%6.3f)",
      "collect style header statcmd, level(value)",
      "collect preview",
      "collect remap statcmd[3]=statcmd[1], fortags(var[bpsystol])",
      "collect remap statcmd[3]=statcmd[2], fortags(var[bpdiast])",
      'collect label levels statcmd 1 "Systolic BP" 2 "Diastolic BP", modify',
      "collect style header statcmd, level(label)",
      "collect preview",
      "collect remap colname[bpsystol bpdiast] = mycol[mean mean]"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Systolic BP\\s+Diastolic BP")
  expect_manual_output_match(res, "2 items remapped in collection Table")
})
