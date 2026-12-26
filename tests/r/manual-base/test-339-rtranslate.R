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

test_that("translate: manual translator, transmap, printer, translate, and print workflows", {
  res <- run_manual_example(
    c(
      # translator query / set / reset on smcl2ps (per [R] translate)
      "translator query",
      "translator query smcl2ps",
      'display "DEF_RMARGIN=" r(rmargin)',
      'display "DEF_CMDNUM=" r(cmdnumber)',
      'display "DEF_PAGESIZE=" r(pagesize)',
      "translator set smcl2ps rmargin 1.5",
      "translator query smcl2ps",
      'display "NEW_RMARGIN=" r(rmargin)',
      "translator reset smcl2ps",
      "translator query smcl2ps",
      'display "RST_RMARGIN=" r(rmargin)',
      # transmap define / query / clear and unknown-extension errors
      "transmap define .odd .txt",
      "transmap query .odd",
      'display "MAP_ODD=" r(suffix)',
      "transmap query",
      "capture noisily print read.me",
      'display "RC_PRINT_ME=" _rc',
      "transmap define .me .txt",
      "transmap query .me",
      'display "MAP_ME=" r(suffix)',
      "transmap define .me",
      "transmap query .me",
      'display "MAP_ME_CLEARED=" r(suffix)',
      # translate SMCL log to plain text log & print both + like(txt)
      "log using mylog.smcl, replace",
      'display "hello from smcl log"',
      "log close",
      "translate mylog.smcl mylog.log",
      "translate mylog.smcl mylog.ps",
      "capture noisily translate myfile.odd2 myfile.ps",
      'display "RC_TRANS_ODD=" _rc',
      "print mylog.log",
      # printer define / query (Unix-only facility in [R] translate)
      "printer query prn",
      'display "PRN_SUF=" r(suffix)',
      'printer define lexmark ps "lpr -Plexmark < @"',
      "printer query lexmark",
      'display "LEX_SUF=" r(suffix)',
      "printer define lexmark",
      "capture noisily printer query lexmark",
      'display "RC_LEX_DEL=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # translator defaults, set, reset
  expect_manual_output_match(res, "\\bsmcl2ps\\b")
  expect_manual_output_match(res, "\\bsmcl2prn\\b")
  expect_manual_output_match(res, "\\blog2ps\\b")
  expect_identical(manual_tag(res, "DEF_RMARGIN"), "1.00")
  expect_identical(manual_tag(res, "DEF_CMDNUM"), "on")
  expect_identical(manual_tag(res, "DEF_PAGESIZE"), "letter")
  expect_identical(manual_tag(res, "NEW_RMARGIN"), "1.50")
  expect_identical(manual_tag(res, "RST_RMARGIN"), "1.00")
  # transmap define / query / clear
  expect_identical(manual_tag(res, "MAP_ODD"), "txt")
  expect_manual_output_match(res, "\\.odd\\s+\\.txt")
  expect_equal(manual_num(res, "RC_PRINT_ME"), 111)
  expect_manual_output_match(res, "translator me2prn not found")
  expect_identical(manual_tag(res, "MAP_ME"), "txt")
  expect_identical(manual_tag(res, "MAP_ME_CLEARED"), "me")
  # translate errors on unknown translator, strips SMCL when translating to .log
  expect_equal(manual_num(res, "RC_TRANS_ODD"), 111)
  expect_manual_output_match(res, "translator odd22ps not found")
  expect_true(file.exists(file.path(res$workdir, "mylog.log")))
  expect_true(file.exists(file.path(res$workdir, "mylog.ps")))
  smcl_lines <- readLines(file.path(res$workdir, "mylog.smcl"), warn = FALSE)
  log_lines <- readLines(file.path(res$workdir, "mylog.log"), warn = FALSE)
  expect_true(any(grepl("\\{smcl\\}", smcl_lines)))
  expect_true(any(grepl("hello from smcl log", log_lines, fixed = TRUE)))
  expect_false(any(grepl("\\{(smcl|txt|com|res|hline|sf|ul|bf|it|error|inp)\\b", log_lines, perl = TRUE)))
  # printer define / query / delete
  expect_identical(manual_tag(res, "PRN_SUF"), "ps")
  expect_identical(manual_tag(res, "LEX_SUF"), "ps")
  expect_equal(manual_num(res, "RC_LEX_DEL"), 111)
})

