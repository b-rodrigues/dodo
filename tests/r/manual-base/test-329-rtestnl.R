# Stata 19 Base Reference Manual — testnl
# https://www.stata.com/manuals/rtestnl.pdf
#
#   use "earnings.dta"
#   xtgee ln_w grade age c.age#c.age, corr(exchangeable) nolog
#   testnl -_b[age]/(2*_b[c.age#c.age]) = 16 + 1/_b[grade]

test_that("testnl: manual example output", {
  res <- run_manual_example(
    c(
      "use \"earnings.dta\"",
      "xtgee ln_w grade age c.age#c.age, corr(exchangeable) nolog",
      "testnl -_b[age]/(2*_b[c.age#c.age]) = 16 + 1/_b[grade]"
    )
    , data = c("earnings")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "GEE\\s+population-averaged\\s+model\\s+Number\\s+of\\s+obs\\s+=\\s+1,326")
  expect_manual_output_match(res, "grade\\s+\\.0749686\\s+\\.0066111\\s+11\\.34\\s+0\\.000\\s+\\.062011\\s+\\.0879261")
  expect_manual_output_match(res, "age\\s+\\.1080806\\s+\\.0235861\\s+4\\.58\\s+0\\.000\\s+\\.0618526\\s+\\.1543086")
  expect_manual_output_match(res, "c\\.age#c\\.age\\s+-\\.0016253\\s+\\.0004739\\s+-3\\.43\\s+0\\.001")
  expect_manual_output_match(res, "_cons\\s+-\\.8788933\\s+\\.2830899\\s+-3\\.10\\s+0\\.002\\s+-1\\.433739\\s+-\\.3240473")
  expect_manual_output_match(res, "chi2\\(1\\)\\s*=\\s*1\\.71")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.1914")
})

