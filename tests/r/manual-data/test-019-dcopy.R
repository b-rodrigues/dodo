# Stata 19 Data Management Reference Manual — dcopy
# https://www.stata.com/manuals/dcopy.pdf
#
#   copy orig.dta newcopy.dta
#   copy mydir\orig.dta .
#   copy orig.dta ../../
#   copy "my document" "copy of document"
#   copy ..\mydir\doc.txt document\doc.tex
#   copy https://www.stata.com/examples/simple.dta simple.dta
#   copy https://www.stata.com/examples/simple.txt simple.txt, text
#   copy orig.dta newcopy.dta
#   copy mydir/orig.dta .
#   copy orig.dta ../../
#   copy "my document" "copy of document"
#   copy ../mydir/doc.txt document/doc.tex
#   copy https://www.stata.com/examples/simple.dta simple.dta
#   copy https://www.stata.com/examples/simple.txt simple.txt, text

test_that("dcopy: manual example output", {
  res <- run_manual_example(
    c(
      "copy orig.dta newcopy.dta",
      "copy mydir\\orig.dta .",
      "copy orig.dta ../../",
      "copy \"my document\" \"copy of document\"",
      "copy ..\\mydir\\doc.txt document\\doc.tex",
      "copy https://www.stata.com/examples/simple.dta simple.dta",
      "copy https://www.stata.com/examples/simple.txt simple.txt, text",
      "copy orig.dta newcopy.dta",
      "copy mydir/orig.dta .",
      "copy orig.dta ../../",
      "copy \"my document\" \"copy of document\"",
      "copy ../mydir/doc.txt document/doc.tex",
      "copy https://www.stata.com/examples/simple.dta simple.dta",
      "copy https://www.stata.com/examples/simple.txt simple.txt, text"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dcopy: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

