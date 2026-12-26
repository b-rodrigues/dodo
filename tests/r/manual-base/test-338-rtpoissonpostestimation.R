# Stata 19 Base Reference Manual — tpoissonpostestimation
# https://www.stata.com/manuals/rtpoissonpostestimation.pdf
#
#   use "runshoes.dta"
#   summarize mpweek, detail
#   quietly tpoisson shoes rpweek mpweek male age married
#   margins, at(mpweek=(12.5 27.5 32.5)) predict(cm)

test_that("tpoissonpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"runshoes.dta\"",
      "summarize mpweek, detail",
      "quietly tpoisson shoes rpweek mpweek male age married",
      "margins, at(mpweek=(12.5 27.5 32.5)) predict(cm)"
    )
    , data = c("runshoes")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "25%\\s+12\\.5")
  expect_manual_output_match(res, "50%\\s+27\\.5")
  expect_manual_output_match(res, "75%\\s+32\\.5")
  expect_manual_output_match(res, "Mean\\s+24\\.71167")
  expect_manual_output_match(res, "Std\\. dev\\.\\s+14\\.34934")
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+60")
  expect_manual_output_match(res, "1\\s+1\\.942149\\s+\\.2111564\\s+9\\.20\\s+0\\.000\\s+1\\.52829\\s+2\\.356008")
  expect_manual_output_match(res, "2\\s+2\\.376253\\s+\\.1714522\\s+13\\.86\\s+0\\.000\\s+2\\.040213\\s+2\\.712293")
  expect_manual_output_match(res, "3\\s+2\\.564339\\s+\\.1948129\\s+13\\.16\\s+0\\.000\\s+2\\.182513\\s+2\\.946165")
})

