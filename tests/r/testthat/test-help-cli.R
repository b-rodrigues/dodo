# CLI tests for `dodo --help <cmd>`, `dodo help <cmd>`, and in-script `help <cmd>`

test_that("dodo --help <cmd> and dodo help <cmd> return syntax and official Stata 19 manual URLs", {
  bin <- dodo_bin()

  out1 <- suppressWarnings(system2(bin, args = c("--help", "xtreg"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out1, "status"))
  txt1 <- paste(out1, collapse = "\n")
  expect_true(grepl("https://www.stata.com/manuals/xtxtreg.pdf", txt1, fixed = TRUE))
  expect_true(grepl("https://www.stata.com/help.cgi?xtreg", txt1, fixed = TRUE))
  expect_true(grepl("xtreg depvar", txt1, fixed = TRUE))

  out2 <- suppressWarnings(system2(bin, args = c("help", "teffects"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out2, "status"))
  txt2 <- paste(out2, collapse = "\n")
  expect_true(grepl("https://www.stata.com/manuals/causalteffects.pdf", txt2, fixed = TRUE))

  out3 <- suppressWarnings(system2(bin, args = c("--help", "unknowncmd123"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out3, "status"))
  txt3 <- paste(out3, collapse = "\n")
  expect_true(grepl("https://www.stata.com/help.cgi?unknowncmd123", txt3, fixed = TRUE))

  # Plain `dodo --help` still shows standard CLI usage
  out_cli <- suppressWarnings(system2(bin, args = c("--help"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out_cli, "status"))
  expect_true(grepl("Usage: dodo", paste(out_cli, collapse = "\n"), fixed = TRUE))
})

test_that("in-script `help xtreg` prints Stata 19 manual URL without --allow-gui-noop", {
  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines("help xtreg", tf)

  res <- run_dodo(tf, tempdir(), quiet = FALSE)
  expect_equal(res$status, 0L)
  out <- paste(res$output, collapse = "\n")
  expect_true(grepl("https://www.stata.com/manuals/xtxtreg.pdf", out, fixed = TRUE))
})

test_that("dodo help supports --list, --search, and typo suggestions", {
  bin <- dodo_bin()

  out_list <- suppressWarnings(system2(bin, args = c("help", "--list"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out_list, "status"))
  txt_list <- paste(out_list, collapse = "\n")
  expect_true(grepl("regress", txt_list, fixed = TRUE))
  expect_true(grepl("xtreg", txt_list, fixed = TRUE))
  expect_true(grepl("Total:", txt_list, fixed = TRUE))

  out_search <- suppressWarnings(system2(bin, args = c("help", "--search", "panel"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out_search, "status"))
  txt_search <- paste(out_search, collapse = "\n")
  expect_true(grepl("xtreg", txt_search, fixed = TRUE))

  out_typo <- suppressWarnings(system2(bin, args = c("help", "regresz"), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out_typo, "status"))
  txt_typo <- paste(out_typo, collapse = "\n")
  expect_true(grepl("Did you mean:", txt_typo, fixed = TRUE))
  expect_true(grepl("regress", txt_typo, fixed = TRUE))
})

test_that("dodo supports -e inline execution, run -, --timing, and shell completions", {
  bin <- dodo_bin()

  out_e <- suppressWarnings(system2(bin, args = c("-e", shQuote("display 40 + 2")), stdout = TRUE, stderr = TRUE))
  expect_null(attr(out_e, "status"))
  expect_true(any(grepl("42", out_e, fixed = TRUE)))

  out_run_e <- suppressWarnings(system2(
    bin,
    args = c("run", "--timing", "-e", shQuote("display 21 * 2")),
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(out_run_e, "status"))
  txt_run_e <- paste(out_run_e, collapse = "\n")
  expect_true(grepl("42", txt_run_e, fixed = TRUE))
  expect_true(grepl("Elapsed:", txt_run_e, fixed = TRUE))

  out_stdin <- suppressWarnings(system2(
    bin,
    args = c("run", "-"),
    input = "set obs 4\ngenerate x = _n\nsummarize x\n",
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(out_stdin, "status"))
  expect_true(grepl("2.5", paste(out_stdin, collapse = "\n"), fixed = TRUE))

  for (sh in c("bash", "zsh", "fish")) {
    out_comp <- suppressWarnings(system2(bin, args = c("completions", sh), stdout = TRUE, stderr = TRUE))
    expect_null(attr(out_comp, "status"))
    expect_true(length(out_comp) > 10L)
    expect_true(grepl("dodo", paste(out_comp, collapse = "\n"), fixed = TRUE))
  }
})

test_that("dodo repl supports --no-banner, -e, dot-commands, and multiline continuations", {
  bin <- dodo_bin()

  script_lines <- c(
    "generate double y = 2 * _n",
    ".vars",
    ".status",
    ".help",
    ".quit"
  )
  out <- suppressWarnings(system2(
    bin,
    args = c("repl", "--no-banner", "--no-color", "-e", shQuote("set obs 3")),
    input = script_lines,
    stdout = TRUE,
    stderr = TRUE
  ))
  expect_null(attr(out, "status"))
  txt <- paste(out, collapse = "\n")
  expect_true(!grepl("EXPERIMENTAL", txt, fixed = TRUE))
  expect_true(grepl("y", txt, fixed = TRUE))
  expect_true(grepl("3 obs x 1 vars", txt, fixed = TRUE))
  expect_true(grepl("REPL dot-commands:", txt, fixed = TRUE))
})
