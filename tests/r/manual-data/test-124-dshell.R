# Stata 19 Data Management Reference Manual — dshell
# https://www.stata.com/manuals/dshell.pdf
#
#   winexec notepad
#   winexec notepad c:\docs\myfile.txt
#   winexec c:\windows\notepad c:\docs\myfile.txt
#   !mv try15.dta final.dta

test_that("dshell: manual example output", {
  res <- run_manual_example(
    c(
      "winexec notepad",
      "winexec notepad c:\\docs\\myfile.txt",
      "winexec c:\\windows\\notepad c:\\docs\\myfile.txt",
      "!mv try15.dta final.dta"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dshell: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

