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
