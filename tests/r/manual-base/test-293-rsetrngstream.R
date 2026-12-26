# Stata 19 Base Reference Manual — setrngstream
# https://www.stata.com/manuals/rsetrngstream.pdf
#
#   clear all
#   use "auto.dta"
#   set rng mt64s
#   set rngstream 1
#   set seed 12345
#   bootstrap, reps(100) saving(machine1, replace): regress mpg weight gear foreign
#   clear all
#   use "auto.dta"
#   set rng mt64s
#   set rngstream 2
#   set seed 12345
#   bootstrap, reps(100) saving(machine2, replace): regress mpg weight gear foreign
#   clear all
#   use machine1
#   append using machine2
#   bstat

test_that("setrngstream: manual example output", {
  res <- run_manual_example(
    c(
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 1",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine1, replace): regress mpg weight gear foreign",
      "clear all",
      'use "auto.dta"',
      "set rng mt64s",
      "set rngstream 2",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine2, replace): regress mpg weight gear foreign",
      "clear all",
      "use machine1",
      "append using machine2",
      "bstat"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Wald\\s+chi2\\(3\\)\\s*=\\s*191\\.66")
  expect_manual_output_match(res, "weight\\s+-\\.006139\\s+\\.0005462\\s+-11\\.24\\s+0\\.000\\s+-\\.0072095\\s+-\\.0050685")
  expect_manual_output_match(res, "Wald\\s+chi2\\(3\\)\\s*=\\s*121\\.48")
  expect_manual_output_match(res, "weight\\s+-\\.006139\\s+\\.0005909\\s+-10\\.39\\s+0\\.000\\s+-\\.0072972\\s+-\\.0049809")
  expect_manual_output_match(res, "Bootstrap\\s+results\\s+Number\\s+of\\s+obs\\s*=\\s*74")
  expect_manual_output_match(res, "Replications\\s*=\\s*200")
  expect_manual_output_match(res, "weight\\s+-\\.006139\\s+\\.0005678\\s+-10\\.81\\s+0\\.000\\s+-\\.0072519\\s+-\\.0050262")
  expect_manual_output_match(res, "gear_ratio\\s+1\\.457113\\s+1\\.266586\\s+1\\.15\\s+0\\.250\\s+-1\\.02535\\s+3\\.939577")
  expect_manual_output_match(res, "foreign\\s+-2\\.221682\\s+1\\.187847\\s+-1\\.87\\s+0\\.061\\s+-4\\.549819\\s+\\.1064562")
  expect_manual_output_match(res, "_cons\\s+36\\.10135\\s+4\\.562644\\s+7\\.91\\s+0\\.000\\s+27\\.15873\\s+45\\.04397")
})
