# Stata 19 Multiple-Imputation Reference Manual — mi replace0
# https://www.stata.com/manuals/mimireplace0.pdf

test_that("mi replace0 updates m=0 and propagates changes to m>0 preserving imputations", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input pid x y",
      "1 10 1",
      "2 20 .",
      "3 30 3",
      "end",
      "mi set wide",
      "mi register imputed y",
      "mi register regular x",
      "mi set M = 2",
      "replace _1_y = 22 in 2",
      "replace _2_y = 25 in 2",
      'save "my_midata.dta", replace',
      "mi extract 0, clear",
      "replace x = 200 if pid == 2",
      "gen z = x + 1",
      "drop if pid == 3",
      'mi replace0 using "my_midata.dta", id(pid)',
      'save "replaced.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  out <- haven::read_dta(file.path(res$workdir, "replaced.dta"))
  expect_equal(nrow(out), 2L)
  expect_equal(as.numeric(out$pid), c(1, 2))
  expect_equal(as.numeric(out$x), c(10, 200))
  expect_equal(as.numeric(out$z), c(11, 201))
  expect_equal(as.numeric(out$`_1_y`), c(1, 22), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_y`), c(1, 25), tolerance = 1e-6)
})
