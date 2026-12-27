# Stata 19 Data Management Reference Manual — sort
# https://www.stata.com/manuals/dsort.pdf
#
# Main example:
#   use "auto.dta"
#   keep make mpg weight
#   sort mpg, stable
#   list make mpg in 1/5
#   list in -5/l
#   describe
#   replace mpg=13 in 1
#   describe
#   replace mpg=12 in 1
#   sort mpg
#
# Further examples:
#   sort mpg weight
#   list in 1/8, sep(4)
#   generate negmpg = -mpg
#   sort negmpg
#   list in 1/5
#   sort make
#   list in 1/5

test_that("dsort: manual example sorts by mpg and tracks changes", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "keep make mpg weight",
    "sort mpg, stable",
    "list make mpg in 1/5",
    "list in -5/l",
    "describe",
    "replace mpg=13 in 1",
    "describe",
    "replace mpg=12 in 1",
    "sort mpg"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+Linc\\. Continental\\s+12")
  expect_manual_output_match(res, "2\\.\\s+Linc\\. Mark V\\s+12")
  expect_manual_output_match(res, "3\\.\\s+Cad\\. Deville\\s+14")
  expect_manual_output_match(res, "4\\.\\s+Cad\\. Eldorado\\s+14")
  expect_manual_output_match(res, "5\\.\\s+Linc\\. Versailles\\s+14")
  expect_manual_output_match(res, "70\\.\\s+Toyota Corolla\\s+31\\s+2,200")
  expect_manual_output_match(res, "71\\.\\s+Plym\\. Champ\\s+34\\s+1,800")
  expect_manual_output_match(res, "72\\.\\s+Datsun 210\\s+35\\s+2,020")
  expect_manual_output_match(res, "73\\.\\s+Subaru\\s+35\\s+2,050")
  expect_manual_output_match(res, "74\\.\\s+VW Diesel\\s+41\\s+2,040")
  expect_manual_output_match(res, "Sorted by:\\s+mpg")
  expect_manual_output_match(res, "Sorted by:\\s*$")
  expect_manual_output_match(res, "\\(1 real change made\\)")
})

test_that("dsort: manual example sorts on multiple variables and descending keys", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "sort mpg weight",
    "list in 1/8, sep(4)",
    "generate negmpg = -mpg",
    "sort negmpg",
    "list in 1/5",
    "sort make",
    "list in 1/5"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+Linc\\. Mark V\\b.*\\b12\\b.*\\b4,720\\b")
  expect_manual_output_match(res, "2\\.\\s+Linc\\. Continental\\b.*\\b12\\b.*\\b4,840\\b")
  expect_manual_output_match(res, "3\\.\\s+Peugeot 604\\b.*\\b14\\b.*\\b3,420\\b")
  expect_manual_output_match(res, "4\\.\\s+Linc\\. Versailles\\b.*\\b14\\b.*\\b3,830\\b")
  expect_manual_output_match(res, "5\\.\\s+Cad\\. Eldorado\\b.*\\b14\\b.*\\b3,900\\b")
  expect_manual_output_match(res, "6\\.\\s+Merc\\. Cougar\\b.*\\b14\\b.*\\b4,060\\b")
  expect_manual_output_match(res, "1\\.\\s+VW Diesel\\b.*\\b41\\b.*\\b2,040\\b.*-41")
  expect_manual_output_match(res, "2\\.\\s+Datsun 210\\b.*\\b35\\b.*\\b2,020\\b.*-35")
  expect_manual_output_match(res, "3\\.\\s+Subaru\\b.*\\b35\\b.*\\b2,050\\b.*-35")
  expect_manual_output_match(res, "4\\.\\s+Plym\\. Champ\\b.*\\b34\\b.*\\b1,800\\b.*-34")
  expect_manual_output_match(res, "5\\.\\s+Toyota Corolla\\b.*\\b31\\b.*\\b2,200\\b.*-31")
  expect_manual_output_match(res, "1\\.\\s+AMC Concord\\b.*\\b22\\b.*\\b2,930\\b.*-22")
  expect_manual_output_match(res, "2\\.\\s+AMC Pacer\\b.*\\b17\\b.*\\b3,350\\b.*-17")
  expect_manual_output_match(res, "3\\.\\s+AMC Spirit\\b.*\\b22\\b.*\\b2,640\\b.*-22")
  expect_manual_output_match(res, "4\\.\\s+Audi 5000\\b.*\\b17\\b.*\\b2,830\\b.*-17")
  expect_manual_output_match(res, "5\\.\\s+Audi Fox\\b.*\\b23\\b.*\\b2,070\\b.*-23")
})

test_that("dsort: R oracle confirms the sorted auto rows", {
  d <- manual_read_df("auto")
  d$make <- trimws(d$make)
  o <- order(d$mpg, d$weight)
  expect_equal(d$make[o][1:5], c(
    "Linc. Mark V", "Linc. Continental", "Peugeot 604",
    "Linc. Versailles", "Cad. Eldorado"
  ))
  o2 <- order(d$mpg, seq_len(nrow(d)))
  expect_equal(d$make[o2][1:5], c(
    "Linc. Continental", "Linc. Mark V", "Cad. Deville",
    "Cad. Eldorado", "Linc. Versailles"
  ))
})
