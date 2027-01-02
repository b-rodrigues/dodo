# Stata 19 Multiple-Imputation Reference Manual — mi copy
# https://www.stata.com/manuals/mimicopy.pdf

test_that("mi copy copies flongsep collections and updates active name", {
  res <- run_manual_example(
    c(
      'use "miproto.dta", clear',
      "mi convert flongsep myflongsep, clear",
      "mi copy newname",
      "mi query",
      'display "AFTER_COPY_STYLE=" r(style)',
      'display "AFTER_COPY_NAME=" r(name)',
      'display "AFTER_COPY_M=" r(M)',
      "capture mi copy myflongsep",
      'display "NO_REPLACE_RC=" _rc',
      "mi copy myflongsep, replace",
      'display "AFTER_REPLACE_NAME=" r(name)',
      "mi query",
      'display "Q_NAME=" r(name)',
      "mi erase newname"
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "AFTER_COPY_STYLE"), "flongsep")
  expect_identical(manual_tag(res, "AFTER_COPY_NAME"), "newname")
  expect_equal(manual_num(res, "AFTER_COPY_M"), 2)
  expect_equal(manual_num(res, "NO_REPLACE_RC"), 602)
  expect_identical(manual_tag(res, "Q_NAME"), "myflongsep")

  expect_true(file.exists(file.path(res$workdir, "myflongsep.dta")))
  expect_true(file.exists(file.path(res$workdir, "_1_myflongsep.dta")))
  expect_true(file.exists(file.path(res$workdir, "_2_myflongsep.dta")))
  expect_false(file.exists(file.path(res$workdir, "newname.dta")))
  expect_false(file.exists(file.path(res$workdir, "_1_newname.dta")))
  expect_false(file.exists(file.path(res$workdir, "_2_newname.dta")))
})
