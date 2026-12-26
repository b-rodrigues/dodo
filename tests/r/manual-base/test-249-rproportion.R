# Stata 19 Base Reference Manual — proportion
# https://www.stata.com/manuals/rproportion.pdf
#
#   use "auto2.dta"
#   proportion rep78
#   marginsplot

test_that("proportion: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto2.dta\"",
      "proportion rep78",
      "marginsplot"
    )
    , data = c("auto2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Proportion\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+69")
  expect_manual_output_match(res, "Poor\\s+\\.0289855\\s+\\.0201966\\s+\\.0070794\\s+\\.1110924")
  expect_manual_output_match(res, "Fair\\s+\\.115942\\s+\\.0385422\\s+\\.058317\\s+\\.2173648")
  expect_manual_output_match(res, "Average\\s+\\.4347826\\s+\\.0596787\\s+\\.3214848\\s+\\.5553295")
})

