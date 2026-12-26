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
      "use \"auto.dta\"",
      "set rng mt64s",
      "set rngstream 1",
      "set seed 12345",
      "bootstrap, reps(100) saving(machine1, replace): regress mpg weight gear foreign",
      "clear all",
      "use \"auto.dta\"",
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
  expect_manual_output_match(res, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "weight\\s+-\\.006139\\s+\\.0005462\\s+-11\\.24\\s+0\\.000\\s+-\\.0072095\\s+-\\.0050685")
  expect_manual_output_match(res, "gear_ratio\\s+1\\.457113\\s+1\\.271301\\s+1\\.15\\s+0\\.252\\s+-1\\.03459\\s+3\\.948817")
  expect_manual_output_match(res, "foreign\\s+-2\\.221682\\s+1\\.090115\\s+-2\\.04\\s+0\\.042\\s+-4\\.358267\\s+-\\.0850957")
})

test_that("setrngstream: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

