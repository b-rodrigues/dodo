# Stata 19 Base Reference Manual — dotplot
# https://www.stata.com/manuals/rdotplot.pdf
#
# Examples 1-6 use auto.dta, dotgr.dta, and dotdose.dta. dotplot produces a
# graph and stores the horizontal and vertical dot densities in r(nx) and r(ny).
#   set seed 123456789
#   set obs 1000
#   generate norm = rnormal()
#   dotplot norm, title("Normal distribution, sample size 1000")
#   use auto, clear
#   dotplot mpg, over(foreign) nx(25) ny(10) center median bar
#   use dotgr
#   dotplot g1r1-g1r10, ytitle("Tumor volume, cu mm")
#   use dotdose
#   label define symbol 0 "o" 1 "x"
#   label values case symbol
#   dotplot dose, over(strata) m(none) mlabels(case) mlabp(0) center
#   use auto, clear
#   generate byte hi_price = (price>10000) if price < .
#   label define symbol 0 "|" 1 "o"
#   label values hi_price symbol
#   dotplot weight, over(gear_ratio) m(none) mlabels(hi_price) mlabp(0) center xlabel(#5)
#   set seed 123456789
#   set obs 10000
#   generate norm0 = rnormal()
#   generate norm1 = rnormal() + 1
#   generate norm2 = rnormal() + 2
#   label variable norm0 "N(0,1)"
#   label variable norm1 "N(1,1)"
#   label variable norm2 "N(2,1)"
#   dotplot norm0 norm1 norm2

test_that("dotplot: manual examples 1-6 commands and stored densities", {
  res <- run_manual_example(
    c(
      "set seed 123456789",
      "set obs 1000",
      "generate norm = rnormal()",
      'dotplot norm, title("Normal distribution, sample size 1000")',
      'use "auto.dta", clear',
      "dotplot mpg, over(foreign) nx(25) ny(10) center median bar",
      'display "DP_NX=" r(nx)',
      'display "DP_NY=" r(ny)',
      'use "dotgr.dta", clear',
      'dotplot g1r1-g1r10, ytitle("Tumor volume, cu mm")',
      'use "dotdose.dta", clear',
      'label define symbol 0 "o" 1 "x"',
      "label values case symbol",
      "dotplot dose, over(strata) m(none) mlabels(case) mlabp(0) center",
      'use "auto.dta", clear',
      "generate byte hi_price = (price>10000) if price < .",
      'label define symbol 0 "|" 1 "o"',
      "label values hi_price symbol",
      "dotplot weight, over(gear_ratio) m(none) mlabels(hi_price) mlabp(0) center xlabel(#5)",
      "set seed 123456789",
      "set obs 10000",
      "generate norm0 = rnormal()",
      "generate norm1 = rnormal() + 1",
      "generate norm2 = rnormal() + 2",
      'label variable norm0 "N(0,1)"',
      'label variable norm1 "N(1,1)"',
      'label variable norm2 "N(2,1)"',
      "dotplot norm0 norm1 norm2"
    ),
    data = c("dotgr", "dotdose")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "DP_NX"), 25)
  expect_equal(manual_num(res, "DP_NY"), 10)
})

test_that("dotplot: R oracle validates the manual datasets and density options", {
  auto <- manual_auto_df()
  expect_equal(nrow(auto), 74)
  expect_true(all(c("mpg", "foreign", "weight", "gear_ratio", "price") %in% names(auto)))

  dotgr <- haven::read_dta(manual_data_path("dotgr"))
  expect_equal(nrow(dotgr), 20)
  expect_equal(names(dotgr), paste0("g1r", 1:10))
  expect_true(all(vapply(dotgr, is.numeric, logical(1))))
  expect_true(all(unlist(dotgr) >= 0, na.rm = TRUE))

  dotdose <- haven::read_dta(manual_data_path("dotdose"))
  expect_equal(dim(dotdose), c(129, 3))
  expect_true(all(c("strata", "dose", "case") %in% names(dotdose)))
  expect_setequal(unique(as.integer(dotdose$case)), c(0L, 1L))
  expect_true(all(as.numeric(dotdose$dose) >= 0))
  expect_equal(length(unique(dotdose$strata)), 13)
})
