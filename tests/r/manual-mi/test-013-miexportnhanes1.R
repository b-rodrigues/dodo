# Stata 19 Multiple-Imputation Reference Manual — mi export nhanes1
# https://www.stata.com/manuals/mimiexportnhanes1.pdf

test_that("mi export nhanes1 exports miproto.dta with passiveok matching Stata 19", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "capture mi export nhanes1 mynh, replace",
      'display "NOPAS_RC=" _rc',
      "mi export nhanes1 mynh, passiveok replace"
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "NOPAS_RC"), 198)

  nh0 <- haven::read_dta(file.path(res$workdir, "mynh.dta"))
  nh1 <- haven::read_dta(file.path(res$workdir, "mynh1.dta"))
  nh2 <- haven::read_dta(file.path(res$workdir, "mynh2.dta"))

  expect_equal(as.numeric(nh0$seqn), c(1, 2))
  expect_equal(as.numeric(nh0$a), c(1, 4))
  expect_equal(as.numeric(nh0$bif), c(1, 2))
  expect_equal(as.numeric(nh0$cif), c(1, 2))

  expect_equal(as.numeric(nh1$bmi), c(2, 4.5), tolerance = 1e-6)
  expect_equal(as.numeric(nh1$cmi), c(3, 8.5), tolerance = 1e-6)
  expect_equal(as.numeric(nh2$bmi), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(nh2$cmi), c(3, 9.5), tolerance = 1e-6)
})
