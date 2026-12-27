# Stata 19 Data Management Reference Manual — zipfile
# https://www.stata.com/manuals/dzipfile.pdf
#
# Example 1:
#   zipfile *.dta, saving(myfiles)
#   zipfile ???/*.dta, saving(myfiles, replace)
#
# Example 2:
#   unzipfile myfiles, replace

test_that("dzipfile: manual example 1 zips top-level .dta files", {
  res <- run_manual_example(
    c(
      "shell rm -f auto.dta",
      "zipfile *.dta, saving(myfiles)",
      "shell test -s myfiles.zip && echo ZIPOK",
      "display \"ARCHIVED=\" r(archived)",
      "display \"TOTAL=\" r(total)"
    ),
    files = list(
      "a.dta" = "a",
      "b.dta" = "b",
      "notes.txt" = "ignore"
    ),
    data = character(0)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "ZIPOK")
  expect_identical(manual_num(res, "ARCHIVED"), 2)
  expect_identical(manual_num(res, "TOTAL"), 2)
})

test_that("dzipfile: manual example 1 replaces archive and zips subdirectories", {
  res <- run_manual_example(
    c(
      "shell rm -f auto.dta",
      "zipfile *.dta, saving(myfiles)",
      "zipfile ???/*.dta, saving(myfiles, replace)",
      "display \"ARCHIVED=\" r(archived)",
      "shell test -s myfiles.zip && echo ZIPOK"
    ),
    files = list(
      "a.dta" = "a",
      "dta/x.dta" = "x",
      "abc/y.dta" = "y",
      "eps/z.dta" = "z",
      "toolong/w.dta" = "w"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "ZIPOK")
  expect_identical(manual_num(res, "ARCHIVED"), 3)
})

test_that("dzipfile: manual example 2 unzips myfiles and replaces existing files", {
  res <- run_manual_example(
    c(
      "shell rm -f auto.dta",
      "zipfile *.dta, saving(myfiles)",
      "shell rm -f a.dta b.dta",
      "unzipfile myfiles, replace",
      "display \"EXTRACTED=\" r(extracted)",
      "display \"TOTAL=\" r(total)",
      "shell test -f a.dta && test -f b.dta && echo UNZIPOK"
    ),
    files = list(
      "a.dta" = "a",
      "b.dta" = "b"
    ),
    data = character(0)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "UNZIPOK")
  expect_identical(manual_num(res, "EXTRACTED"), 2)
  expect_identical(manual_num(res, "TOTAL"), 2)
})
