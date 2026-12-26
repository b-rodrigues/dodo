# Stata 19 Base Reference Manual — zippostestimation
# https://www.stata.com/manuals/rzippostestimation.pdf
#
#   use "fish.dta"
#   zip count persons livebait, inflate(child camper)
#   predict numfish
#   summarize numfish

test_that("zippostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fish.dta\"",
      "zip count persons livebait, inflate(child camper)",
      "predict numfish",
      "summarize numfish"
    )
    , data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "numfish\\s+250\\s+2\\.770999\\s+3\\.269588\\s+\\.079269\\s+13\\.55015")
})

