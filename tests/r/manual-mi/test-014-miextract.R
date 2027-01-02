# Stata 19 Multiple-Imputation Reference Manual — mi extract
# https://www.stata.com/manuals/mimiextract.pdf

test_that("mi extract retrieves m=0 and m=# as unset datasets across styles", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi extract 0, clear",
      "mi query",
      'display "M0_STYLE=[" r(style) "]"',
      'save "ext0.dta", replace',
      'use "miproto.dta", clear',
      "mi convert flong, clear",
      "mi extract 2, clear",
      "mi query",
      'display "M2_STYLE=[" r(style) "]"',
      'save "ext2.dta", replace'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "M0_STYLE"), "[]")
  expect_identical(manual_tag(res, "M2_STYLE"), "[]")

  e0 <- haven::read_dta(file.path(res$workdir, "ext0.dta"))
  expect_identical(names(e0), c("a", "b", "c"))
  expect_equal(as.numeric(e0$a), c(1, 4))
  expect_equal(as.numeric(e0$b), c(2, NA))
  expect_equal(as.numeric(e0$c), c(3, NA))

  e2 <- haven::read_dta(file.path(res$workdir, "ext2.dta"))
  expect_identical(names(e2), c("a", "b", "c"))
  expect_equal(as.numeric(e2$b), c(2, 5.5), tolerance = 1e-6)
  expect_equal(as.numeric(e2$c), c(3, 9.5), tolerance = 1e-6)
})
