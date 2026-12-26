# Stata 19 Base Reference Manual — tabulatesummarize
# https://www.stata.com/manuals/rtabulatesummarize.pdf
#
#   use "auto.dta"
#   tabulate foreign
#   tabulate foreign, summarize(mpg)

test_that("tabulatesummarize: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "tabulate foreign",
      "tabulate foreign, summarize(mpg)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Domestic\\s+52\\s+70\\.27\\s+70\\.27")
  expect_manual_output_match(res, "Foreign\\s+22\\s+29\\.73\\s+100\\.00")
  expect_manual_output_match(res, "Domestic\\s+19\\.826923\\s+4\\.7432972\\s+52")
  expect_manual_output_match(res, "Foreign\\s+24\\.772727\\s+6\\.6111869\\s+22")
})

