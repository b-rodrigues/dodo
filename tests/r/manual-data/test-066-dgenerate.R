# Stata 19 Data Management Reference Manual — generate
# https://www.stata.com/manuals/dgenerate.pdf
#
# Example 1:
#   use genxmpl1
#   generate age2=age^2      // variable age2 already defined; r(110)
#   replace age2=age^2       // (204 real changes made)
# Example 2:
#   use genxmpl2, clear
#   list name
#   generate lastname=word(name,2)
#   describe
# Example 3:
#   use genxmpl3, clear
#   generate int age2=age^2  // (9 missing values generated)
# Technical note:
#   use genxmpl3, clear
#   generate int age2=age^2 if age>30 // (290 missing values generated)
# Example 4:
#   use genxmpl4, clear
#   list
#   replace odd=5 in 3        // (1 real change made)

test_that("dgenerate: manual example 1 refuses to overwrite an existing variable", {
  res <- run_manual_example(c(
    "use \"genxmpl1.dta\"",
    "generate age2=age^2"
  ), data = c("genxmpl1"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "\\(Wages of women\\)")
  expect_manual_output_match(res, "variable age2 already defined")
  expect_manual_output_match(res, "r\\(110\\)")
})

test_that("dgenerate: manual example 1 replaces age2 and reports changes", {
  res <- run_manual_example(c(
    "use \"genxmpl1.dta\"",
    "replace age2=age^2"
  ), data = c("genxmpl1"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(204 real changes made\\)")
})

test_that("dgenerate: manual example 2 creates a str9 lastname from word()", {
  res <- run_manual_example(c(
    "use \"genxmpl2.dta\", clear",
    "list name",
    "generate lastname=word(name,2)",
    "describe",
    "list lastname"
  ), data = c("genxmpl2"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Johanna Roman")
  expect_manual_output_match(res, "Zachary Bimslager")
  expect_manual_output_match(res, "Observations:\\s+5\\s+Variables:\\s+2|Observations:\\s+5")
  expect_manual_output_match(res, "name\\s+str17\\s+%17s")
  expect_manual_output_match(res, "lastname\\s+str9\\s+%9s")
  expect_manual_output_match(res, "Roman")
  expect_manual_output_match(res, "Mikulin")
  expect_manual_output_match(res, "Vela")
  expect_manual_output_match(res, "Crow")
  expect_manual_output_match(res, "Bimslager")
})

test_that("dgenerate: manual example 3 generates int age2 and reports missing values", {
  res <- run_manual_example(c(
    "use \"genxmpl3.dta\", clear",
    "generate int age2=age^2",
    "describe age2"
  ), data = c("genxmpl3"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(9 missing values generated\\)")
  expect_manual_output_match(res, "age2\\s+int\\s+")
})

test_that("dgenerate: technical note generates age2 only when age>30", {
  res <- run_manual_example(c(
    "use \"genxmpl3.dta\", clear",
    "generate int age2=age^2 if age>30",
    "count if missing(age2)"
  ), data = c("genxmpl3"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(290 missing values generated\\)")
  expect_manual_output_match(res, "^\\s*290\\s*$")
})

test_that("dgenerate: manual example 4 replaces one value in genxmpl4", {
  res <- run_manual_example(c(
    "use \"genxmpl4.dta\", clear",
    "list",
    "replace odd=5 in 3",
    "list"
  ), data = c("genxmpl4"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "3\\.\\s+-8\\s+6")
  expect_manual_output_match(res, "\\(1 real change made\\)")
  expect_manual_output_match(res, "3\\.\\s+5\\s+6")
})

test_that("dgenerate: R oracle validates the manual change and missing-value counts", {
  d1 <- manual_read_df("genxmpl1")
  expect_equal(dim(d1), c(488L, 7L))
  expect_equal(sum(d1$age^2 != d1$age2), 204L)

  d2 <- manual_read_df("genxmpl2")
  expect_equal(dim(d2), c(5L, 1L))
  expect_equal(words <- vapply(strsplit(d2$name, " "), `[[`, character(1), 2),
               c("Roman", "Mikulin", "Vela", "Crow", "Bimslager"))
  expect_equal(max(nchar(words)), 9L)

  d3 <- manual_read_df("genxmpl3")
  expect_equal(sum(is.na(d3$age^2)), 9L)
  expect_equal(sum(is.na(d3$age) | d3$age <= 30), 290L)

  d4 <- manual_read_df("genxmpl4")
  expect_equal(d4$odd, c(1, 3, -8, 7, 9))
  expect_equal(d4$even, c(2, 4, 6, 8, 10))
})
