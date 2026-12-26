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
      'display "TRANSLATED_SUM=" 40+2',
      "log close",
      "translate mylog.smcl mylog.log",
      "print mylog.log"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  smcl_path <- file.path(res$workdir, "mylog.smcl")
  log_path <- file.path(res$workdir, "mylog.log")
  expect_true(file.exists(smcl_path))
  expect_true(file.exists(log_path))
  expect_gt(file.info(log_path)$size, 0)

  smcl_lines <- readLines(smcl_path, warn = FALSE)
  log_lines <- readLines(log_path, warn = FALSE)
  expect_true(any(grepl("\\{smcl\\}", smcl_lines)))
  expect_true(
    any(grepl("TRANSLATED_SUM=42", log_lines, fixed = TRUE)),
    info = paste(log_lines, collapse = "\n")
  )
  expect_false(
    any(grepl("\\{(smcl|txt|com|res|hline|sf|ul|bf|it|error|inp)\\b", log_lines, perl = TRUE)),
    info = paste(log_lines, collapse = "\n")
  )
})

