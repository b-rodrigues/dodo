# Stata 19 Base Reference Manual — reg3postestimation
# https://www.stata.com/manuals/rreg3postestimation.pdf
#
#   use "supDem.dta"
#   global demand "(qDemand: quantity price pcompete income)"
#   global supply "(qSupply: quantity price praw)"
#   reg3 $demand $supply, endog(price)
#   summarize pcompete, meanonly
#   replace pcompete = r(mean)
#   summarize income, meanonly
#   replace income = r(mean)
#   summarize praw, meanonly
#   replace praw = r(mean)
#   predict demand, equation(qDemand)
#   predict supply, equation(qSupply)
#   graph twoway line demand price, sort || line supply price, ytitle(" ") legend(label(1 "Fitted values: qDemand") label(2 "Fitted values: qSupply"))

test_that("reg3postestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"supDem.dta\"",
      "global demand \"(qDemand: quantity price pcompete income)\"",
      "global supply \"(qSupply: quantity price praw)\"",
      "reg3 $demand $supply, endog(price)",
      "summarize pcompete, meanonly",
      "replace pcompete = r(mean)",
      "summarize income, meanonly",
      "replace income = r(mean)",
      "summarize praw, meanonly",
      "replace praw = r(mean)",
      "predict demand, equation(qDemand)",
      "predict supply, equation(qSupply)",
      "graph twoway line demand price, sort || line supply price, ytitle(\" \") legend(label(1 \"Fitted values: qDemand\") label(2 \"Fitted values: qSupply\"))"
    )
    , data = c("supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("reg3postestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("supDem")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

