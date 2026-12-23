# Integration tests for Track E headless SVG graphics:
#   - histogram + graph export file.svg, replace
#   - scatter / line / twoway (scatter ...) (line ...) + graph export
#   - tsline with tsset + saving(file.svg, replace)

test_that("histogram, scatter, twoway, and tsline generate valid SVG files", {
  out_dir <- tempfile("dodo_svg_")
  dir.create(out_dir, recursive = TRUE)
  on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)

  hist_svg <- file.path(out_dir, "hist.svg")
  scat_svg <- file.path(out_dir, "scat.svg")
  tw_svg <- file.path(out_dir, "twoway.svg")
  ts_svg <- file.path(out_dir, "tsline.svg")

  do_code <- sprintf('
    clear
    set obs 30
    gen t = _n
    gen x = _n / 5
    gen y = 2 * x + mod(_n, 3)
    gen y2 = 1.8 * x + 1

    histogram y, bin(8) frequency title("Y Distribution") xtitle("Y")
    graph export "%s", replace

    scatter y x, title("Y vs X")
    graph export "%s", replace

    twoway (scatter y x) (line y2 x), title("Overlay") xtitle("X") ytitle("Outcome")
    graph export "%s", replace

    tsset t
    tsline y y2, title("Time Series") saving("%s", replace)
  ', hist_svg, scat_svg, tw_svg, ts_svg)

  tf <- tempfile(fileext = ".do")
  on.exit(unlink(tf), add = TRUE)
  writeLines(do_code, tf)

  # Note: runs WITHOUT --allow-gui-noop!
  res <- run_dodo(tf, out_dir, quiet = FALSE)
  expect_equal(res$status, 0L)

  for (f in c(hist_svg, scat_svg, tw_svg, ts_svg)) {
    expect_true(file.exists(f))
    txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
    expect_true(grepl("^<svg xmlns=", txt))
    expect_true(grepl("</svg>", txt))
  }

  hist_txt <- paste(readLines(hist_svg, warn = FALSE), collapse = "\n")
  expect_true(grepl("Y Distribution", hist_txt, fixed = TRUE))
  expect_true(grepl("Frequency", hist_txt, fixed = TRUE))
  expect_true(grepl("<rect ", hist_txt, fixed = TRUE))

  scat_txt <- paste(readLines(scat_svg, warn = FALSE), collapse = "\n")
  expect_true(grepl("<circle ", scat_txt, fixed = TRUE))

  tw_txt <- paste(readLines(tw_svg, warn = FALSE), collapse = "\n")
  expect_true(grepl("<circle ", tw_txt, fixed = TRUE))
  expect_true(grepl("<path d=", tw_txt, fixed = TRUE))
  expect_true(grepl("Overlay", tw_txt, fixed = TRUE))

  ts_txt <- paste(readLines(ts_svg, warn = FALSE), collapse = "\n")
  expect_true(grepl("<path d=", ts_txt, fixed = TRUE))
  expect_true(grepl("Time Series", ts_txt, fixed = TRUE))
})
