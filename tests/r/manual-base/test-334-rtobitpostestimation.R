# Stata 19 Base Reference Manual — tobitpostestimation
# https://www.stata.com/manuals/rtobitpostestimation.pdf
#
#   use "mroz87.dta"
#   tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)
#   margins, dydx(wedyrs) predict(ystar(0,.))
#   margins, dydx(wedyrs) predict(ystar(0,.)) at(wedyrs=(8(1)17))

test_that("tobitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"mroz87.dta\"",
      "tobit whrs75 nwinc wedyrs wexper c.wexper#c.wexper wifeage kl6 k618, ll(0)",
      "margins, dydx(wedyrs) predict(ystar(0,.))",
      "margins, dydx(wedyrs) predict(ystar(0,.)) at(wedyrs=(8(1)17))"
    )
    , data = c("mroz87")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Average\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+753")
})

test_that("tobitpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("mroz87")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 753L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

