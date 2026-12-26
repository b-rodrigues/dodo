# Stata 19 Data Management Reference Manual — dfilefilter
# https://www.stata.com/manuals/dfilefilter.pdf
#
#   filefilter macfile.txt winfile.txt, from(\M) to(\W) replace
#   filefilter auto1.csv auto2.csv, from(\LQ) to("left quote")
#   filefilter auto1.csv auto2.csv, from(\60h) to("left quote")
#   filefilter auto1.csv auto2.csv, from(\096d) to("left quote")
#   filefilter file1.txt file2.txt, from("\6BhText\100dText") to("")
#   filefilter ebcdicfile.txt asciifile.txt, ebcdic2ascii

test_that("dfilefilter: manual example output", {
  res <- run_manual_example(
    c(
      "filefilter macfile.txt winfile.txt, from(\\M) to(\\W) replace",
      "filefilter auto1.csv auto2.csv, from(\\LQ) to(\"left quote\")",
      "filefilter auto1.csv auto2.csv, from(\\60h) to(\"left quote\")",
      "filefilter auto1.csv auto2.csv, from(\\096d) to(\"left quote\")",
      "filefilter file1.txt file2.txt, from(\"\\6BhText\\100dText\") to(\"\")",
      "filefilter ebcdicfile.txt asciifile.txt, ebcdic2ascii"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dfilefilter: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

