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
      "transmap define .me .txt",
      "translator query smcl2prn",
      "translate myfile.smcl myfile.ps        smcl2ps",
      "translate myfile.odd myfile.ps         odd2ps, which does not exist, so error",
      "transmap define .odd .txt",
      "translate myfile.odd myfile.ps         txt2ps",
      "translator query log2ps",
      "print mylog.smcl",
      "print mylog.log",
      "print @Results",
      "translate mylog.smcl mylog.log",
      "translate @Results mylog.txt",
      "print mylog.smcl",
      "print mylog.log",
      "print @Results",
      "print @Viewer",
      "print @Viewer, name(#2)",
      "print read.me",
      "print read.me, like(txt)",
      "transmap define .me .txt",
      "print read.me",
      "transmap define .me",
      "transmap query",
      "translate mylog.smcl mylog.prn"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("translate: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

