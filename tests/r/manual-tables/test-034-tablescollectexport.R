# Stata 19 Customizable Tables and Collected Results Reference Manual — collect export
# https://www.stata.com/manuals/tablescollectexport.pdf
#
# Quick-start syntax:
#   . collect export myfile.xlsx
#   . collect export myfile, as(xlsx)
#   . collect export table1.docx, replace dofile(table1)
#   . collect export table1.tex, tableonly
#   . collect export table1.html, tableonly cssfile(styles)
# Stored results: s(filename), s(collection), s(noisily), s(dofile), s(cssfile).

test_that("collectexport: manual quick start exports xlsx, tex, docx and html", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "collect clear",
      "quietly: collect _r_b _r_se: regress bpsystol age weight",
      "collect layout (colname) (result)",
      "collect export myfile.xlsx",
      'display "FILE=" s(filename)',
      'display "COLL=" s(collection)',
      'display "NOISILY=" s(noisily)',
      "collect export myfile2, as(xlsx)",
      'display "FILE2=" s(filename)',
      "collect export table1.tex, tableonly",
      "collect export table1.docx, replace dofile(table1)",
      "collect export table1.html, tableonly cssfile(styles)",
      'display "DOFILE=" s(dofile)',
      'display "CSSFILE=" s(cssfile)'
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "COLL"), "default")
  expect_equal(manual_tag(res, "NOISILY"), "0")
  expect_true(grepl("myfile\\.xlsx$", manual_tag(res, "FILE")))
  expect_true(grepl("myfile2\\.xlsx$", manual_tag(res, "FILE2")))
  expect_true(grepl("table1", manual_tag(res, "DOFILE")))
  expect_true(grepl("styles", manual_tag(res, "CSSFILE")))

  for (f in c("myfile.xlsx", "myfile2.xlsx", "table1.tex", "table1.docx",
              "table1.do", "table1.html")) {
    expect_true(file.exists(file.path(res$workdir, f)), info = f)
  }
  tex <- paste(readLines(file.path(res$workdir, "table1.tex"), warn = FALSE), collapse = "\n")
  expect_false(grepl("documentclass", tex, fixed = TRUE))
  expect_true(grepl("tabular", tex, fixed = TRUE))
})
