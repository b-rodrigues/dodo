# Stata 19 Base Reference Manual — pk
# https://www.stata.com/manuals/rpk.pdf
#
#   use "auc.dta"
#   list, abbrev(14)
#   pkexamine time concentration

test_that("pk: manual example output", {
  res <- run_manual_example(
    c(
      'use "auc.dta", clear',
      "list, abbrev(14)",
      "pkexamine time concentration"
    )
    , data = c("auc")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "13\\.\\s+1\\s+32\\s+1\\.6")
  expect_manual_output_match(res, "Maximum concentration =\\s+4\\.7")
  expect_manual_output_match(res, "Time of maximum concentration =\\s+3")
  expect_manual_output_match(res, "Time of last observation \\(Tmax\\) =\\s+32")
  expect_manual_output_match(res, "Elimination rate =\\s+0\\.0279")
  expect_manual_output_match(res, "Half life =\\s+24\\.8503")
  expect_manual_output_match(res, "85\\.24\\s+142\\.603\\s+107\\.759\\s+142\\.603")
})

