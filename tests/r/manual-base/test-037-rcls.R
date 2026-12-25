# Stata 19 Base Reference Manual — cls
# https://www.stata.com/manuals/rcls.pdf
#
# cls clears the interactive Results window and prints no statistical output.
# There is no data-based worked example to reproduce in a noninteractive
# batch do-file.

test_that("cls: manual entry has no runnable batch example", {
  skip("cls clears the interactive Results window only; no noninteractive example to test.")
})
