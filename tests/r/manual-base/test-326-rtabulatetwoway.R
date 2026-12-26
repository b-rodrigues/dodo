# Stata 19 Base Reference Manual — tabulatetwoway
# https://www.stata.com/manuals/rtabulatetwoway.pdf
#
#   use "hiway2.dta"
#   tabulate spdcat rate
#   tabulate spdcat rate, row
#   tabulate spdcat rate, row column cell
#   tabulate spdcat rate, row nofreq

test_that("tabulatetwoway: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hiway2.dta\"",
      "tabulate spdcat rate",
      "tabulate spdcat rate, row",
      "tabulate spdcat rate, row column cell",
      "tabulate spdcat rate, row nofreq"
    )
    , data = c("hiway2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "40 to 50\\s+3\\s+5\\s+3\\s+11")
  expect_manual_output_match(res, "55 to 50\\s+19\\s+6\\s+1\\s+26")
  expect_manual_output_match(res, "Above 60\\s+2\\s+0\\s+0\\s+2")
  expect_manual_output_match(res, "Total\\s+24\\s+11\\s+4\\s+39")
  expect_manual_output_match(res, "40 to 50\\s+27\\.27\\s+45\\.45\\s+27\\.27\\s+100\\.00")
  expect_manual_output_match(res, "55 to 50\\s+73\\.08\\s+23\\.08\\s+3\\.85\\s+100\\.00")
  expect_manual_output_match(res, "Above 60\\s+100\\.00\\s+0\\.00\\s+0\\.00\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+61\\.54\\s+28\\.21\\s+10\\.26\\s+100\\.00")
  expect_manual_output_match(res, "12\\.50\\s+45\\.45\\s+75\\.00\\s+28\\.21")
  expect_manual_output_match(res, "79\\.17\\s+54\\.55\\s+25\\.00\\s+66\\.67")
  expect_manual_output_match(res, "8\\.33\\s+0\\.00\\s+0\\.00\\s+5\\.13")
  expect_manual_output_match(res, "48\\.72\\s+15\\.38\\s+2\\.56\\s+66\\.67")
})

