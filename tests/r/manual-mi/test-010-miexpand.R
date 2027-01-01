# Stata 19 Multiple-Imputation Reference Manual — mi expand
# https://www.stata.com/manuals/mimiexpand.pdf

test_that("mi expand duplicates observations consistently across m=0..M", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi expand 2, gen(is_dup)",
      'save "exp.dta", replace'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  out <- haven::read_dta(file.path(res$workdir, "exp.dta"))
  expect_equal(nrow(out), 4L)
  expect_equal(as.numeric(out$is_dup), c(0, 0, 1, 1))
  expect_equal(as.numeric(out$`_1_b`), c(2, 4.5, 2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(out$`_2_b`), c(2, 5.5, 2, 5.5), tolerance = 1e-6)
})
