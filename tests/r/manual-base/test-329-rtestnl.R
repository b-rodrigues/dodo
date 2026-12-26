# Stata 19 Base Reference Manual — testnl
# https://www.stata.com/manuals/rtestnl.pdf
#
#   use "earnings.dta"
#   xtgee ln_w grade age c.age#c.age, corr(exchangeable) nolog
#   testnl -_b[age]/(2*_b[c.age#c.age]) = 16 + 1/_b[grade]
#   testnl _b[x4] = _b[x1]
#   test _b[x4] = _b[x1]
#   testnl _b[mpg]*_b[weight] = 1
#   testnl _b[mpg] = 1/_b[weight]
#   test mpg = 0
#   test _b[mpg] = 0
#   testnl mpg=0
#   testnl mpg=0
#   testnl mpg=0
#   testnl _b[weight]*mpg = 1
#   testnl _b[weight]*_b[mpg] = 1

test_that("testnl: manual example output", {
  res <- run_manual_example(
    c(
      "use \"earnings.dta\"",
      "xtgee ln_w grade age c.age#c.age, corr(exchangeable) nolog",
      "testnl -_b[age]/(2*_b[c.age#c.age]) = 16 + 1/_b[grade]",
      "testnl _b[x4] = _b[x1]",
      "test _b[x4] = _b[x1]",
      "testnl _b[mpg]*_b[weight] = 1",
      "testnl _b[mpg] = 1/_b[weight]",
      "test mpg = 0",
      "test _b[mpg] = 0",
      "testnl mpg=0",
      "testnl mpg=0",
      "testnl mpg=0",
      "testnl _b[weight]*mpg = 1",
      "testnl _b[weight]*_b[mpg] = 1"
    )
    , data = c("earnings")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "GEE\\s+population-averaged\\s+model\\s+Number\\s+of\\s+obs\\s+=\\s+1,326")
  expect_manual_output_match(res, "grade\\s+\\.0749686\\s+\\.0066111\\s+11\\.34\\s+0\\.000\\s+\\.062011\\s+\\.0879261")
  expect_manual_output_match(res, "age\\s+\\.1080806\\s+\\.0235861\\s+4\\.58\\s+0\\.000\\s+\\.0618526\\s+\\.1543086")
  expect_manual_output_match(res, "_cons\\s+-\\.8788933\\s+\\.2830899\\s+-3\\.10\\s+0\\.002\\s+-1\\.433739\\s+-\\.3240473")
})

test_that("testnl: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("earnings")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 1326L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

