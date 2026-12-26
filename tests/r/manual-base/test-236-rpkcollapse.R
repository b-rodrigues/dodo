# Stata 19 Base Reference Manual — pkcollapse
# https://www.stata.com/manuals/rpkcollapse.pdf
#
#   use "pkdata.dta"
#   list, sep(0)
#   pkcollapse time conc1 conc2, id(id) stat(auc) keep(seq)
#   list, sep(8) abbrev(10)

test_that("pkcollapse: manual example output", {
  res <- run_manual_example(
    c(
      'use "pkdata.dta", clear',
      "list, sep(0)",
      "pkcollapse time conc1 conc2, id(id) stat(auc) keep(seq)",
      "list, sep(8) abbrev(10)"
    )
    , data = c("pkdata")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+150\\.9643\\s+218\\.5551")
  expect_manual_output_match(res, "2\\.\\s+2\\s+1\\s+146\\.7606\\s+133\\.3201")
  expect_manual_output_match(res, "9\\.\\s+9\\s+2\\s+137\\.0627\\s+139\\.7382")
  expect_manual_output_match(res, "16\\.\\s+16\\s+2\\s+145\\.3823\\s+158\\.5146")
})

