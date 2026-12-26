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
  expect_manual_output_match(res, "turn\\s+-\\.7610113\\s+\\.150726\\s+-5\\.05\\s+0\\.000\\s+-1\\.061408\\s+-\\.4606147")
  expect_manual_output_match(res, "trunk\\s+-\\.3161825\\s+\\.1282326\\s+-2\\.47\\s+0\\.016\\s+-\\.5717498\\s+-\\.0606152")
  expect_manual_output_match(res, "_cons\\s+55\\.82001\\s+5\\.031107\\s+11\\.09\\s+0\\.000\\s+45\\.79303\\s+65\\.84699")
})

test_that("vce_option: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

