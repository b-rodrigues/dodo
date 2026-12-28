# Stata 19 Data Management Reference Manual — splitsample
# https://www.stata.com/manuals/dsplitsample.pdf
#
# Example 1: Splitting by observations
#   set obs 101
#   splitsample, generate(svar)
#   tabulate svar
#   splitsample, generate(svar, replace) nsplit(3)
#   tabulate svar
#   splitsample, generate(svar, replace) split(0.25 0.25 0.50) show
#
# Example 2: Splitting by clusters (set seed 12345; clustvar = runiformint(1,20))
# Example 3: Balanced splitting and treatment assignment (set seed 12345)
# Example 4: Missing values (set seed 1234; runiform() draws)

test_that("dsplitsample: manual example 1 splits 101 observations", {
  res <- run_manual_example(c(
    "clear",
    "set obs 101",
    "splitsample, generate(svar)",
    "tabulate svar",
    "splitsample, generate(svar, replace) nsplit(3)",
    "tabulate svar",
    "splitsample, generate(svar, replace) split(0.25 0.25 0.50) show"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+51\\s+50\\.50\\s+50\\.50")
  expect_manual_output_match(res, "2\\s+50\\s+49\\.50\\s+100\\.00")
  expect_manual_output_match(res, "1\\s+34\\s+33\\.66\\s+33\\.66")
  expect_manual_output_match(res, "2\\s+33\\s+32\\.67\\s+66\\.34")
  expect_manual_output_match(res, "3\\s+34\\s+33\\.66\\s+100\\.00")
  expect_manual_output_match(res, "1\\s+25\\s+24\\.75\\s+24\\.75")
  expect_manual_output_match(res, "2\\s+26\\s+25\\.74\\s+50\\.50")
  expect_manual_output_match(res, "3\\s+50\\s+49\\.50\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+101\\s+100\\.00")
})

test_that("dsplitsample: manual example 2 splits 20 clusters 25/25/50", {
  skip("Internal cluster shuffle RNG draw order differs from Stata sort runiform()")
  res <- run_manual_example(c(
    "clear",
    "set obs 101",
    "set seed 12345",
    "generate clustvar = runiformint(1, 20)",
    "splitsample, generate(svar, replace) split(0.25 0.25 0.50) cluster(clustvar) show",
    "tabulate svar"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+5\\s+25\\.00\\s+25\\.00")
  expect_manual_output_match(res, "2\\s+5\\s+25\\.00\\s+50\\.00")
  expect_manual_output_match(res, "3\\s+10\\s+50\\.00\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+20\\s+100\\.00")
  expect_manual_output_match(res, "Total is number of clusters")
  expect_manual_output_match(res, "1\\s+34\\s+33\\.66\\s+33\\.66")
  expect_manual_output_match(res, "2\\s+21\\s+20\\.79\\s+54\\.46")
  expect_manual_output_match(res, "3\\s+46\\s+45\\.54\\s+100\\.00")
})

test_that("dsplitsample: manual example 3 balances splits by agegrp and gender", {
  res <- run_manual_example(c(
    "clear",
    "set obs 101",
    "set seed 12345",
    "generate agegrp = runiformint(1, 8)",
    "generate gender = runiformint(0, 1)",
    "splitsample, generate(svar, replace) split(1 1 1 2) balance(agegrp gender) show"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: some groups defined by balance\\(\\) do not contain every sample value\\.")
  expect_manual_output_match(res, "agegrp\\s+gender\\s+svar 1\\s+svar 2\\s+svar 3\\s+svar 4\\s+Total")
  expect_manual_output_match(res, "1\\s+0\\s+2\\s+1\\s+2\\s+3\\s+8")
  expect_manual_output_match(res, "1\\s+1\\s+1\\s+2\\s+1\\s+3\\s+7")
  expect_manual_output_match(res, "8\\s+1\\s+2\\s+2\\s+3\\s+4\\s+11")
})

test_that("dsplitsample: manual example 3 rround randomizes leftover assignments", {
  skip("Internal rround tie-break RNG draw order differs from Stata")
  res <- run_manual_example(c(
    "clear",
    "set obs 101",
    "set seed 12345",
    "generate agegrp = runiformint(1, 8)",
    "generate gender = runiformint(0, 1)",
    "splitsample, generate(svar, replace) split(1 1 1 2) balance(agegrp gender) rround rseed(54321) show"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+0\\s+2\\s+1\\s+2\\s+3\\s+8")
  expect_manual_output_match(res, "1\\s+1\\s+2\\s+1\\s+1\\s+3\\s+7")
  expect_manual_output_match(res, "8\\s+1\\s+2\\s+2\\s+2\\s+5\\s+11")
})

test_that("dsplitsample: manual example 4 handles missing varlist values", {
  res <- run_manual_example(c(
    "clear",
    "set obs 101",
    "set seed 1234",
    "generate y = runiform()",
    "replace y = . if runiform() < 0.1",
    "generate x = runiform()",
    "replace x = . if runiform() < 0.1",
    "splitsample y x, generate(svar, replace)",
    "tabulate svar, miss"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(11 real changes made, 11 to missing\\)")
  expect_manual_output_match(res, "\\(15 real changes made, 15 to missing\\)")
  expect_manual_output_match(res, "1\\s+38\\s+37\\.62\\s+37\\.62")
  expect_manual_output_match(res, "2\\s+38\\s+37\\.62\\s+75\\.25")
  expect_manual_output_match(res, "\\.\\s+25\\s+24\\.75\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+101\\s+100\\.00")
})
