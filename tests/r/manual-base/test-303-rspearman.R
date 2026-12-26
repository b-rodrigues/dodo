# Stata 19 Base Reference Manual — spearman
# https://www.stata.com/manuals/rspearman.pdf
#
#   use "states2.dta"
#   pwcorr mrgrate divorce_rate medage, sig
#   spearman mrgrate divorce_rate medage, stats(rho p)
#   ktau mrgrate divorce_rate medage, stats(taua taub p)

test_that("spearman: manual example output", {
  res <- run_manual_example(
    c(
      "use \"states2.dta\"",
      "pwcorr mrgrate divorce_rate medage, sig",
      "spearman mrgrate divorce_rate medage, stats(rho p)",
      "ktau mrgrate divorce_rate medage, stats(taua taub p)"
    )
    , data = c("states2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "medage\\s+0\\.0011\\s+-0\\.1526\\s+1\\.0000")
  expect_manual_output_match(res, "medage\\s+-0\\.4869\\s+-0\\.2455\\s+1\\.0000")
  expect_manual_output_match(res, "medage\\s+-0\\.3486\\s+-0\\.1698\\s+0\\.9845")
})

