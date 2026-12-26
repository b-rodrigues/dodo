# Stata 19 Base Reference Manual — mlexp postestimation
# https://www.stata.com/manuals/rmlexppostestimation.pdf
#
# Uses the mlexp substitutable-expression syntax and postestimation predict xb:
#   use auto.dta
#   mlexp (ln(normalden(mpg, {xb: weight foreign _cons}, {sigma})))
#   predict mu, xb

test_that("mlexppostestimation: predict xb after mlexp", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "mlexp (ln(normalden(mpg, {xb: weight foreign _cons}, {sigma})))",
      "predict mu, xb",
      "count if !missing(mu)",
      'display "MLEXP_N=" r(N)',
      "summarize mu"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Maximum likelihood estimation")
  expect_equal(manual_num(res, "MLEXP_N"), 74)
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean")
})
