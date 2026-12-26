# Stata 19 Base Reference Manual — prtest
# https://www.stata.com/manuals/rprtest.pdf
#
#   use "auto.dta"
#   prtest foreign == 0.4

test_that("prtest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "prtest foreign == 0.4"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "One-sample\\s+test\\s+of\\s+proportion\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "foreign\\s+\\.2972973\\s+\\.0531331\\s+\\.1931583\\s+\\.4014363")
  expect_manual_output_match(res, "z\\s*=\\s*-1\\.8034")
  expect_manual_output_match(res, "Pr\\(Z < z\\)\\s*=\\s*0\\.0357")
  expect_manual_output_match(res, "Pr\\(\\|Z\\| > \\|z\\|\\)\\s*=\\s*0\\.0713")
  expect_manual_output_match(res, "Pr\\(Z > z\\)\\s*=\\s*0\\.9643")
})

