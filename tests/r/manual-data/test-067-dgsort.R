# Stata 19 Data Management Reference Manual — gsort
# https://www.stata.com/manuals/dgsort.pdf
#
# Example 1:
#   use auto
#   gsort price; list make price in 1/10
#   gsort +price; list make price in 1/10
#   gsort -price; list make price in 1/10
#   gsort -make; list make
# Example 2:
#   use bp3
#   gsort id time; list id time bp
#   gsort id -time; list id time bp
# Technical note:
#   gsort -x, gen(revx)
#   by revx: generate rcum = _N if _n==1

test_that("dgsort: manual example 1 sorts auto by price and -make", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "gsort price",
    "list make price in 1/10",
    "gsort +price",
    "list make price in 1/10",
    "gsort -price",
    "list make price in 1/10",
    "gsort -make",
    "list make"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+Merc\\. Zephyr\\s+3,?291")
  expect_manual_output_match(res, "2\\.\\s+Chev\\. Chevette\\s+3,?299")
  expect_manual_output_match(res, "10\\.\\s+Dodge Colt\\s+3,?984")
  expect_manual_output_match(res, "1\\.\\s+Cad\\. Seville\\s+15,?906")
  expect_manual_output_match(res, "2\\.\\s+Cad\\. Eldorado\\s+14,?500")
  expect_manual_output_match(res, "10\\.\\s+Olds Toronado\\s+10,?371")
  expect_manual_output_match(res, "1\\.\\s+Volvo 260\\s*$")
  expect_manual_output_match(res, "2\\.\\s+VW Scirocco\\s*$")
})

test_that("dgsort: manual example 2 sorts bp3 by id and time in both directions", {
  res <- run_manual_example(c(
    "use \"bp3.dta\"",
    "gsort id time",
    "list id time bp, nolabel",
    "gsort id -time",
    "list id time bp, nolabel"
  ), data = c("bp3"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+1\\s+143")
  expect_manual_output_match(res, "2\\.\\s+1\\s+2\\s+150")
  expect_manual_output_match(res, "3\\.\\s+1\\s+3\\s+153")
  expect_manual_output_match(res, "1\\.\\s+1\\s+3\\s+153")
  expect_manual_output_match(res, "3\\.\\s+1\\s+1\\s+143")
})

test_that("dgsort: technical note generate() creates an ascending grouping variable", {
  res <- run_manual_example(c(
    "clear",
    "set obs 5",
    "generate x = _n",
    "gsort -x, gen(revx)",
    "list x revx",
    "by revx: generate rcum = _N if _n==1"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+5\\s+1")
  expect_manual_output_match(res, "5\\.\\s+1\\s+5")
})

test_that("dgsort: R oracle confirms the sorted auto and bp3 orders", {
  auto <- manual_read_df("auto")
  asc <- auto[order(auto$price), ]
  expect_equal(asc$make[1:3],
               c("Merc. Zephyr", "Chev. Chevette", "Chev. Monza"))
  expect_equal(asc$price[10], 3984)
  desc <- auto[order(-auto$price), ]
  expect_equal(desc$make[1], "Cad. Seville")
  expect_equal(desc$price[10], 10371)
  rev_make <- auto[order(auto$make, decreasing = TRUE), ]
  expect_equal(rev_make$make[1], "VW Scirocco")
  expect_equal(rev_make$make[10], "Renault Le Car")

  bp <- manual_read_df("bp3")
  expect_equal(dim(bp), c(75L, 5L))
  first <- bp[order(bp$id, bp$time), ]
  expect_equal(first$bp[1:3], c(143, 150, 153))
  rev <- bp[order(bp$id, -bp$time), ]
  expect_equal(rev$time[1:3], c(3, 2, 1))
  expect_equal(rev$bp[1:3], c(153, 150, 143))
})
