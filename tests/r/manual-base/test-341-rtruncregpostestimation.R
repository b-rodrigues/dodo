# Stata 19 Base Reference Manual — truncreg postestimation
# https://www.stata.com/manuals/rtruncregpostestimation.pdf
#
# Uses [R] truncreg Example 1 on laborsub.dta and exercises predict:
#   use laborsub.dta
#   truncreg whrs kl6 k618 wa we, ll(0)
#   predict xb, xb
#   predict sep, stdp

test_that("truncregpostestimation: predict after manual truncreg example", {
  res <- run_manual_example(
    c(
      'use "laborsub.dta", clear',
      "truncreg whrs kl6 k618 wa we, ll(0)",
      "predict xb, xb",
      "predict sep, stdp",
      "count if !missing(xb)",
      'display "TRUNC_PRED_N=" r(N)',
      "summarize xb sep"
    ),
    data = "laborsub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated regression")
  expect_manual_output_match(res, "Limit: Lower =\\s*0")
  expect_manual_output_match(res, "kl6\\s+-803\\.0042")
  expect_equal(manual_num(res, "TRUNC_PRED_N"), 150)
})
