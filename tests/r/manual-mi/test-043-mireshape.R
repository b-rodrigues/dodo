# Stata 19 Multiple-Imputation Reference Manual — mi reshape
# https://www.stata.com/manuals/mimireshape.pdf

test_that("mi reshape converts long <-> wide consistently across m=0..M", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input i j x",
      "1 1 4.1",
      "1 2 .",
      "2 1 3.3",
      "2 2 3.0",
      "end",
      "mi set wide",
      "mi register imputed x",
      "mi set M = 2",
      "replace _1_x = 4.5 in 2",
      "replace _2_x = 4.9 in 2",
      "mi reshape wide x, i(i) j(j)",
      'save "r_wide.dta", replace',
      "mi reshape long x, i(i) j(j)",
      'save "r_long.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  rw <- haven::read_dta(file.path(res$workdir, "r_wide.dta"))
  expect_equal(nrow(rw), 2L)
  expect_equal(as.numeric(rw$x1), c(4.1, 3.3), tolerance = 1e-6)
  expect_equal(as.numeric(rw$`_1_x2`), c(4.5, 3.0), tolerance = 1e-6)
  expect_equal(as.numeric(rw$`_2_x2`), c(4.9, 3.0), tolerance = 1e-6)

  rl <- haven::read_dta(file.path(res$workdir, "r_long.dta"))
  expect_equal(nrow(rl), 4L)
  expect_equal(as.numeric(rl$`_1_x`[rl$i == 1 & rl$j == 2]), 4.5, tolerance = 1e-6)
  expect_equal(as.numeric(rl$`_2_x`[rl$i == 1 & rl$j == 2]), 4.9, tolerance = 1e-6)
})
