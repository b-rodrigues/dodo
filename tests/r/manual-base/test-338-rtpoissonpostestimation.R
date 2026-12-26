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
  expect_manual_output_match(res, "Predictive\\s+margins\\s+Number\\s+of\\s+obs\\s+=\\s+60")
})

