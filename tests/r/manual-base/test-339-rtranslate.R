# Stata 19 Base Reference Manual — translate
# https://www.stata.com/manuals/rtranslate.pdf
#
# Examples covered:
#   - translator query, query smcl2prn, query log2ps, query smcl2ps,
#     query smcl2pdf, set rmargin 1, set cmdnumber off, reset smcl2ps
#   - PDF font-chain settings (addfonts, autofont, fontdir on smcl2pdf)
#   - transmap define .odd .txt, define .me .txt, define .me, query, query .ext
#   - translate mylog.smcl mylog.log, myfile.smcl myfile.log, myfile.smcl myfile.ps,
#     myfile.odd myfile.ps (before/after transmap), mylog.smcl mylog.prn,
#     mylog.smcl mylog.pdf, @Results mylog.txt, a.b c.d (error),
#     cmdnumber(off) override, and replace/r(602) semantics
#   - print mylog.smcl, mylog.smcl like(txt), mylog.log, read.me (r(111)),
#     read.me like(txt), myfile.smcl printer(lexmark)
#   - printer define prn ps/txt, define lexmark ps, query, query prn/lexmark,
#     delete lexmark (Unix-only facility)
#
# Skipped GUI/window-only or non-runnable syntax-placeholder lines:
#   - print @Results            (GUI Results window print action)
#   - print @Viewer             (GUI Viewer window print action)
#   - print @Viewer, name(#2)   (GUI Viewer window print action)
#   - translator query translator_name          (syntax placeholder)
#   - translate ..., ... cmdnumber(off)         (syntax placeholder; tested with real filenames)
#   - translator set smcl2ps setopt setval      (syntax placeholder)
#   - translator set tname addfonts fontname    (syntax placeholder; tested with smcl2pdf)
#   - translator set tname autofont on | off    (syntax placeholder; tested with smcl2pdf)
#   - translator set tname fontdir fontdirectory (syntax placeholder; tested with smcl2pdf)

test_that("translate: translator query, set, reset, and PDF font settings", {
  res <- run_manual_example(
    c(
      "translator query",
      "translator query smcl2prn",
      "translator query log2ps",
      "translator query smcl2ps",
      'display "DEF_HEADER=" r(header)',
      'display "DEF_LOGO=" r(logo)',
      'display "DEF_CMDNUM=" r(cmdnumber)',
      'display "DEF_FONTSIZE=" r(fontsize)',
      'display "DEF_PAGESIZE=" r(pagesize)',
      'display "DEF_PAGEWIDTH=" r(pagewidth)',
      'display "DEF_PAGEHEIGHT=" r(pageheight)',
      'display "DEF_LMARGIN=" r(lmargin)',
      'display "DEF_RMARGIN=" r(rmargin)',
      'display "DEF_TMARGIN=" r(tmargin)',
      'display "DEF_BMARGIN=" r(bmargin)',
      'display "DEF_SCHEME=" r(scheme)',
      # Manual pp. 10 documents cust1_* / cust2_* color, bold, and underline parameters
      'display "DEF_CUST1_RES_COL=" r(cust1_result_color)',
      'display "DEF_CUST2_ERR_COL=" r(cust2_error_color)',
      'display "DEF_CUST1_LINK_UL=" r(cust1_link_underline)',
      # Set rmargin to 1.5 first so reset genuinely restores 1.00, then exact manual cmds
      "translator set smcl2ps rmargin 1.5",
      "translator query smcl2ps",
      'display "NEW_RMARGIN=" r(rmargin)',
      "translator set smcl2ps rmargin 1",
      "translator query smcl2ps",
      'display "ONE_RMARGIN=" r(rmargin)',
      "translator set smcl2ps cmdnumber off",
      "translator query smcl2ps",
      'display "OFF_CMDNUM=" r(cmdnumber)',
      "translator reset smcl2ps",
      "translator query smcl2ps",
      'display "RST_RMARGIN=" r(rmargin)',
      'display "RST_CMDNUM=" r(cmdnumber)',
      # PDF translator font-chain settings (manual pp. 11-12)
      "translator set smcl2pdf addfonts Helvetica",
      "translator set smcl2pdf autofont off",
      "translator set smcl2pdf fontdir /usr/share/fonts",
      "translator query smcl2pdf",
      'display "PDF_ADDFONTS=" r(addfonts)',
      'display "PDF_AUTOFONT=" r(autofont)',
      'display "PDF_FONTDIR=" r(fontdir)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\bsmcl2ps\\b")
  expect_manual_output_match(res, "\\bsmcl2prn\\b")
  expect_manual_output_match(res, "\\blog2ps\\b")
  expect_manual_output_match(res, "\\bsmcl2log\\b")
  expect_manual_output_match(res, "\\bsmcl2txt\\b")
  expect_manual_output_match(res, "\\bsmcl2pdf\\b")
  expect_identical(manual_tag(res, "DEF_HEADER"), "on")
  expect_identical(manual_tag(res, "DEF_LOGO"), "on")
  expect_identical(manual_tag(res, "DEF_CMDNUM"), "on")
  expect_identical(manual_tag(res, "DEF_FONTSIZE"), "9")
  expect_identical(manual_tag(res, "DEF_PAGESIZE"), "letter")
  expect_identical(manual_tag(res, "DEF_PAGEWIDTH"), "8.50")
  expect_identical(manual_tag(res, "DEF_PAGEHEIGHT"), "11.00")
  expect_identical(manual_tag(res, "DEF_LMARGIN"), "1.00")
  expect_identical(manual_tag(res, "DEF_RMARGIN"), "1.00")
  expect_identical(manual_tag(res, "DEF_TMARGIN"), "1.00")
  expect_identical(manual_tag(res, "DEF_BMARGIN"), "1.00")
  expect_identical(manual_tag(res, "DEF_SCHEME"), "monochrome")
  expect_identical(manual_tag(res, "NEW_RMARGIN"), "1.50")
  expect_identical(manual_tag(res, "ONE_RMARGIN"), "1.00")
  expect_identical(manual_tag(res, "OFF_CMDNUM"), "off")
  expect_identical(manual_tag(res, "RST_RMARGIN"), "1.00")
  expect_identical(manual_tag(res, "RST_CMDNUM"), "on")
  expect_identical(manual_tag(res, "PDF_ADDFONTS"), "Helvetica")
  expect_identical(manual_tag(res, "PDF_AUTOFONT"), "off")
  expect_identical(manual_tag(res, "PDF_FONTDIR"), "/usr/share/fonts")
  # Documented cust1_*/cust2_* parameters on smcl2ps (manual p. 10)
  expect_identical(manual_tag(res, "DEF_CUST1_RES_COL"), "0   0   0")
  expect_identical(manual_tag(res, "DEF_CUST2_ERR_COL"), "255    0   0")
  expect_identical(manual_tag(res, "DEF_CUST1_LINK_UL"), "on")
})

test_that("translate: transmap define/query/clear and extension mapping errors", {
  res <- run_manual_example(
    c(
      "file open fh using read.me, write replace",
      'file write fh "Sample plain text readme line." _n',
      "file close fh",
      "file open fh using myfile.odd, write replace",
      'file write fh "Odd extension text line." _n',
      "file close fh",
      # Unmapped .me fails on print, succeeds with like(txt), succeeds after transmap define
      "capture noisily print read.me",
      'display "RC_PRINT_ME=" _rc',
      "print read.me, like(txt)",
      "transmap define .me .txt",
      "transmap query .me",
      'display "MAP_ME=" r(suffix)',
      "print read.me",
      "transmap define .me",
      "transmap query .me",
      'display "MAP_ME_CLEARED=" r(suffix)',
      # Unmapped .odd fails on translate to .ps, succeeds after transmap define .odd .txt
      "capture noisily translate myfile.odd myfile.ps",
      'display "RC_ODD_BEFORE=" _rc',
      "transmap define .odd .txt",
      "transmap query .odd",
      'display "MAP_ODD=" r(suffix)',
      "transmap query",
      "translate myfile.odd myfile.ps, replace",
      # Unknown translator a.b -> c.d
      "capture noisily translate a.b c.d",
      'display "RC_TRANS_AB=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RC_PRINT_ME"), 111)
  expect_manual_output_match(res, "translator me2prn not found")
  expect_manual_output_match(res, "Sample plain text readme line\\.")
  expect_identical(manual_tag(res, "MAP_ME"), "txt")
  expect_identical(manual_tag(res, "MAP_ME_CLEARED"), "me")
  expect_equal(manual_num(res, "RC_ODD_BEFORE"), 111)
  expect_manual_output_match(res, "translator odd2ps not found")
  expect_identical(manual_tag(res, "MAP_ODD"), "txt")
  expect_manual_output_match(res, "\\.odd\\s+\\.txt")
  expect_equal(manual_num(res, "RC_TRANS_AB"), 111)
  expect_manual_output_match(res, "translator b2d not found")
  odd_ps_path <- file.path(res$workdir, "myfile.ps")
  expect_true(file.exists(odd_ps_path))
  odd_ps <- readLines(odd_ps_path, warn = FALSE)
  expect_true(any(grepl("Odd extension text line\\.", odd_ps)))
  # Honest format check: .ps output should be valid PostScript (starts with %!PS)
  expect_true(
    length(odd_ps) > 0L && grepl("^%!PS", odd_ps[1]),
    info = paste("Expected PostScript header (%!PS) in myfile.ps, got:", paste(head(odd_ps, 5), collapse = "\n"))
  )
})

test_that("translate: SMCL to log, ps, prn, pdf, @Results, and print workflows", {
  res <- run_manual_example(
    c(
      'display "RESULTS_WINDOW_MARKER"',
      "log using mylog.smcl, replace",
      'display "hello from smcl log"',
      'display "2 + 2 = " 2 + 2',
      "log close",
      "copy mylog.smcl myfile.smcl, replace",
      # Translate SMCL to plain text log
      "translate mylog.smcl mylog.log",
      "translate myfile.smcl myfile.log",
      # Translate SMCL to PostScript, verify no-replace error (r(602)), and cmdnumber(off)
      "translate myfile.smcl myfile.ps",
      "capture noisily translate myfile.smcl myfile.ps",
      'display "RC_NOREPLACE=" _rc',
      "translate myfile.smcl myfile_cmdoff.ps, cmdnumber(off) replace",
      # Translate SMCL to prn and pdf
      "translate mylog.smcl mylog.prn",
      "translate mylog.smcl mylog.pdf",
      # Translate @Results window to plain text
      "translate @Results mylog.txt",
      # Print SMCL (rendered), SMCL as plain text like(txt), and plain text log
      "print mylog.smcl",
      "print mylog.log",
      "print mylog.smcl, like(txt)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "RC_NOREPLACE"), 602)

  # Original SMCL log has SMCL directives; translated .log files strip them and keep content
  smcl_lines <- readLines(file.path(res$workdir, "mylog.smcl"), warn = FALSE)
  expect_true(any(grepl("\\{smcl\\}", smcl_lines)))
  for (lf in c("mylog.log", "myfile.log")) {
    lp <- file.path(res$workdir, lf)
    expect_true(file.exists(lp), info = paste("Missing", lf))
    ll <- readLines(lp, warn = FALSE)
    expect_true(any(grepl("hello from smcl log", ll, fixed = TRUE)), info = paste("Missing log content in", lf))
    expect_true(any(grepl("2 + 2 = 4", ll, fixed = TRUE)), info = paste("Missing arithmetic line in", lf))
    expect_false(any(grepl("\\{(smcl|txt|com|res|hline|sf|ul|bf|it|error|inp)\\b", ll, perl = TRUE)),
                 info = paste("Unstripped SMCL tags found in", lf))
  }

  # print mylog.smcl, like(txt) should show raw SMCL directives per manual p. 3
  expect_manual_output_match(res, "\\{smcl\\}")

  # .ps output exists, contains log content, and should be PostScript (%!PS)
  ps_path <- file.path(res$workdir, "myfile.ps")
  expect_true(file.exists(ps_path))
  ps_lines <- readLines(ps_path, warn = FALSE)
  expect_true(any(grepl("hello from smcl log", ps_lines, fixed = TRUE)))
  expect_true(
    length(ps_lines) > 0L && grepl("^%!PS", ps_lines[1]),
    info = paste("Expected PostScript header (%!PS) in myfile.ps, got:", paste(head(ps_lines, 5), collapse = "\n"))
  )

  # .prn output exists and is non-empty
  prn_path <- file.path(res$workdir, "mylog.prn")
  expect_true(file.exists(prn_path))
  expect_gt(file.info(prn_path)$size, 0)

  # .pdf output exists and should be a valid PDF (%PDF-)
  pdf_path <- file.path(res$workdir, "mylog.pdf")
  expect_true(file.exists(pdf_path))
  pdf_head <- readChar(pdf_path, nchars = min(16L, file.info(pdf_path)$size), useBytes = TRUE)
  expect_true(
    grepl("^%PDF-", pdf_head, useBytes = TRUE),
    info = paste("Expected PDF header (%PDF-) in mylog.pdf, got:", paste(charToRaw(pdf_head), collapse = " "))
  )

  # @Results output should capture prior session output, not an empty file
  txt_path <- file.path(res$workdir, "mylog.txt")
  expect_true(file.exists(txt_path))
  txt_lines <- readLines(txt_path, warn = FALSE)
  expect_true(
    any(grepl("RESULTS_WINDOW_MARKER", txt_lines, fixed = TRUE)),
    info = paste("Expected @Results output in mylog.txt to contain RESULTS_WINDOW_MARKER, got:",
                 paste(txt_lines, collapse = "\n"))
  )
})

test_that("translate: Unix printer define, query, route, and delete", {
  res <- run_manual_example(
    c(
      "log using myfile.smcl, replace",
      'display "printer test line"',
      "log close",
      'printer define prn ps "lpr -Plexmark @"',
      "printer query prn",
      'display "PRN1_SUF=" r(suffix)',
      'display "PRN1_CMD=" r(command)',
      'printer define prn txt "lpr -Plexmark < @"',
      "printer query prn",
      'display "PRN2_SUF=" r(suffix)',
      'display "PRN2_CMD=" r(command)',
      'printer define prn ps "lpr < @"',
      "printer query prn",
      'display "PRN3_SUF=" r(suffix)',
      'display "PRN3_CMD=" r(command)',
      'printer define lexmark ps "lpr -Plexmark < @"',
      "printer query lexmark",
      'display "LEX_SUF=" r(suffix)',
      'display "LEX_CMD=" r(command)',
      "print myfile.smcl, printer(lexmark)",
      "printer query",
      "printer define lexmark",
      "capture noisily printer query lexmark",
      'display "RC_LEX_DEL=" _rc'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "PRN1_SUF"), "ps")
  expect_identical(manual_tag(res, "PRN1_CMD"), "lpr -Plexmark @")
  expect_identical(manual_tag(res, "PRN2_SUF"), "txt")
  expect_identical(manual_tag(res, "PRN2_CMD"), "lpr -Plexmark < @")
  expect_identical(manual_tag(res, "PRN3_SUF"), "ps")
  expect_identical(manual_tag(res, "PRN3_CMD"), "lpr < @")
  expect_identical(manual_tag(res, "LEX_SUF"), "ps")
  expect_identical(manual_tag(res, "LEX_CMD"), "lpr -Plexmark < @")
  expect_manual_output_match(res, "printer test line")
  expect_manual_output_match(res, "lexmark\\s+ps\\s+\"lpr -Plexmark < @\"")
  expect_manual_output_match(res, "prn\\s+ps\\s+\"lpr < @\"")
  expect_equal(manual_num(res, "RC_LEX_DEL"), 111)
})
