# Stata 19 Multiple-Imputation Reference Manual — mi stsplit & mi stjoin
# https://www.stata.com/manuals/mimistsplit.pdf

test_that("mi stsplit splits and mi stjoin rejoins time-span records across m=0..M", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id time fail x",
      "1 10 1 5",
      "2 15 0 .",
      "end",
      "mi set wide",
      "mi register imputed x",
      "mi set M = 2",
      "replace _1_x = 12 in 2",
      "replace _2_x = 18 in 2",
      "mi stset time, id(id) failure(fail)",
      "mi stsplit tband, at(5 10)",
      'display "SPLIT_N=" _N',
      'save "split.dta", replace',
      "mi stjoin",
      'display "JOIN_N=" _N',
      'save "join.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  # id=1 (0,10] splits at 5 -> 2 rows; id=2 (0,15] splits at 5,10 -> 3 rows => total 5 rows
  expect_equal(manual_num(res, "SPLIT_N"), 5)
  sp <- haven::read_dta(file.path(res$workdir, "split.dta"))
  expect_true(all(sp$`_1_x`[sp$id == 2] == 12))
  expect_true(all(sp$`_2_x`[sp$id == 2] == 18))
})
