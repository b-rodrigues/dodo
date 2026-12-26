# Stata 19 Base Reference Manual — scobitpostestimation
# https://www.stata.com/manuals/rscobitpostestimation.pdf
#
#   use "auto.dta"
#   keep make mpg weight foreign
#   scobit foreign mpg
#   predict p
#   summarize foreign p

test_that("scobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight foreign",
      "scobit foreign mpg",
      "predict p",
      "summarize foreign p"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "foreign\\s+74\\s+\\.2972973\\s+\\.4601885\\s+0\\s+1")
  # Approx (1e-5): last-digit predicted probability rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*p\\s+", c(74, 0.2974049, 0.182352, 0.0714664, 0.871624), tol = 1e-5)
})

