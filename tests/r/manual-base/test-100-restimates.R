# Stata 19 Base Reference Manual — estimates
# https://www.stata.com/manuals/restimates.pdf
#
# The entry illustrates saving/using estimation results on disk, storing them
# in memory, restoring them, and comparing stored models with estimates table:
#   regress mpg weight displ foreign; estimates save basemodel
#   estimates use basemodel; regress; test foreign==0
#   regress mpg weight displ; estimates store base
#   regress mpg weight displ foreign; estimates store alt
#   estimates table base alt

test_that("estimates: manual overview save, use, store, and comparison table", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight displ foreign",
      "estimates save basemodel",
      "estimates use basemodel",
      "regress",
      "test foreign==0",
      "regress mpg weight displ",
      "estimates store base",
      "regress mpg weight displ foreign",
      "estimates store alt",
      "estimates table base alt"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "file basemodel\\.ster saved")
  expect_manual_output_match(res, "Variable\\s+base\\s+alt")
  expect_manual_output_match(res, "weight\\s+-\\.00656711\\s+-\\.00677449")
  expect_manual_output_match(res, "displacement\\s+\\.00528078\\s+\\.00192865")
  expect_manual_output_match(res, "foreign\\s+-1\\.6006312")
  expect_manual_output_match(res, "_cons\\s+40\\.084522\\s+41\\.847949")
})

test_that("estimates: R oracle reproduces the stored regression coefficients", {
  a <- as.data.frame(manual_auto_df())
  a$foreign_num <- as.numeric(a$foreign)
  base <- lm(mpg ~ weight + displacement, data = a)
  alt <- lm(mpg ~ weight + displacement + foreign_num, data = a)
  expect_equal(unname(coef(base)),
               c(40.084522, -0.00656711, 0.00528078), tolerance = 5e-5)
  expect_equal(unname(coef(alt)),
               c(41.847949, -0.00677449, 0.00192865, -1.6006312),
               tolerance = 5e-5)
  expect_equal(nobs(base), 74)
})
