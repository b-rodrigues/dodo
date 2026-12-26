# Stata 19 Base Reference Manual — translate
# https://www.stata.com/manuals/rtranslate.pdf
#
#   transmap define .me .txt
#   translator query smcl2prn
#   translate myfile.smcl myfile.ps        smcl2ps
#   translate myfile.odd myfile.ps         odd2ps, which does not exist, so error
#   transmap define .odd .txt
#   translate myfile.odd myfile.ps         txt2ps
#   translator query log2ps
#   print mylog.smcl
#   print mylog.log
#   print @Results
#   translate mylog.smcl mylog.log
#   translate @Results mylog.txt
#   print mylog.smcl
#   print mylog.log
#   print @Results
#   print @Viewer
#   print @Viewer, name(#2)
#   print read.me
#   print read.me, like(txt)
#   transmap define .me .txt
#   print read.me
#   transmap define .me
#   transmap query
#   translate mylog.smcl mylog.prn

test_that("translate: manual example output", {
  res <- run_manual_example(
    c(
      "log using mylog.smcl, replace",
      'display "translated line"',
      "log close",
      "translate mylog.smcl mylog.log",
      "print mylog.log"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "translated line")
  expect_true(file.exists(file.path(res$workdir, "mylog.log")))
  expect_gt(file.info(file.path(res$workdir, "mylog.log"))$size, 0)
})

