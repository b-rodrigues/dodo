# Stata 19 Base Reference Manual — BIC note
# https://www.stata.com/bookstore/base-reference-manual/#contents (link to rbicnote.pdf)
#
# The TOC links this topic to https://www.stata.com/manuals/rbicnote.pdf, which
# currently returns HTTP 404, and the entry contains no worked command example.
# Record the topic in the TOC walk and skip until the manual entry is available.

test_that("BIC note: manual entry currently unavailable upstream", {
  skip("The BIC note TOC link (https://www.stata.com/manuals/rbicnote.pdf) returns HTTP 404 and the note has no command example.")
})

test_that("BIC note: R oracle does not apply to a conceptual note", {
  skip("BIC note is a conceptual note with no worked command results to recompute in R.")
})
