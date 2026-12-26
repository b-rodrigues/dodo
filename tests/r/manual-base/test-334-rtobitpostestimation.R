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
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-3819\\.0946")
  expect_manual_output_match(res, "wedyrs\\s+80\\.64541\\s+21\\.58318")
  expect_manual_output_match(res, "Average\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+753")
  expect_manual_output_match(res, "wedyrs\\s+47\\.47306\\s+12\\.6214")
  expect_manual_output_match(res, "1\\s+39\\.58775\\s+8\\.432006\\s+4\\.69\\s+0\\.000\\s+23\\.06132\\s+56\\.11418")
  expect_manual_output_match(res, "2\\s+41\\.4497\\s+9\\.421414")
  expect_manual_output_match(res, "5\\s+46\\.97371\\s+12\\.37208")
  expect_manual_output_match(res, "10\\s+55\\.63887\\s+16\\.8639\\s+3\\.30\\s+0\\.001\\s+22\\.58624\\s+88\\.6915")
})

