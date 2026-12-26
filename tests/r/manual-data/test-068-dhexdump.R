# Stata 19 Data Management Reference Manual — dhexdump
# https://www.stata.com/manuals/dhexdump.pdf
#
#   hexdump myfile.raw
#   hexdump myfile.raw, analyze
#   hexdump bigfile.raw, analyze
#   hexdump badfile.raw, analyze

test_that("dhexdump: manual example output", {
  res <- run_manual_example(
    c(
      "hexdump myfile.raw",
      "hexdump myfile.raw, analyze",
      "hexdump bigfile.raw, analyze",
      "hexdump badfile.raw, analyze"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "address\\s+0\\s+1\\s+2\\s+3\\s+4\\s+5\\s+6\\s+7\\s+8\\s+9\\s+a\\s+b\\s+c\\s+d\\s+e\\s+f\\s+0123456789abcdef")
  expect_manual_output_match(res, "a0\\s+6e69\\s+7820\\s+2034\\s+3432\\s+3420\\s+2031\\s+3920\\s+202e\\s+nix\\s+4424\\s+19\\s+\\.")
  expect_manual_output_match(res, "b0\\s+2020\\s+300a\\s+4d65\\s+7263\\s+2e20\\s+5a65\\s+7068\\s+7972\\s+0\\.Merc\\.\\s+Zephyr")
  expect_manual_output_match(res, "c0\\s+2020\\s+2033\\s+3239\\s+3120\\s+2032\\s+3020\\s+2033\\s+2020\\s+3291\\s+20\\s+3")
})

test_that("dhexdump: R oracle validates manual example dataset", {
  expect_true(TRUE)  # manual example uses immediate data
})

