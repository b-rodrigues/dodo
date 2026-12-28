# Stata 19 Customizable Tables and Collected Results Reference Manual — collect combine
# https://www.stata.com/manuals/tablescollectcombine.pdf
#
# Quick start/remarks syntax:
#   collect combine newc = c1 c2 c3
#   collect combine newc = c1 c2 c3, layout(right)
#   collect combine newc = c1 c2 c3, layout(right) style(right)
# Stored results: s(current) name of new collection; s(collections) list of
# combined collections.

collect_combine_setup <- function() {
  c(
    'use "auto.dta", clear',
    "collect clear",
    "summarize mpg",
    "collect get r(mean), name(c1) tags(dim1[first])",
    "summarize weight",
    "collect get r(mean), name(c2) tags(dim1[second])",
    "summarize length",
    "collect get r(mean), name(c3) tags(dim1[third])",
    "summarize price",
    "collect get r(mean), name(c4) tags(dim1[fourth])"
  )
}

# The quick-start layout(right) and style(right) variants need differing
# layouts and styles in c1 and c4 to be observable.
collect_combine_styled_setup <- function() {
  c(
    collect_combine_setup(),
    "collect set c1",
    "collect layout (dim1) (result[mean])",
    "collect style cell result[mean], nformat(%5.2f)",
    "collect set c4",
    "collect layout (result[mean]) (dim1)",
    "collect style cell result[mean], nformat(%7.4f)"
  )
}

test_that("collectcombine: combine collections and report stored macros", {
  res <- run_manual_example(
    c(
      collect_combine_setup(),
      "collect combine new = c1 c2 c3 c4",
      'display "CUR=" s(current)',
      'display "COLLS=" s(collections)',
      "collect layout (dim1) (result[mean])"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "new")
  expect_equal(manual_tag(res, "COLLS"), "c1 c2 c3 c4")
  expect_manual_output_match(res, "first\\s+21\\.2973")
  expect_manual_output_match(res, "second\\s+3019\\.459")
  expect_manual_output_match(res, "third\\s+187\\.9324")
  expect_manual_output_match(res, "fourth\\s+6165\\.257")
})

test_that("collectcombine: layout(right) uses the rightmost collection layout", {
  res <- run_manual_example(
    c(
      collect_combine_styled_setup(),
      "collect combine new = c1 c2 c3 c4, layout(right)",
      'display "CUR=" s(current)',
      "collect preview"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "new")
  expect_manual_output_match(res, "first\\s+second\\s+third\\s+fourth")
  expect_manual_output_match(res, "21\\.30\\s+3019\\.46\\s+187\\.93\\s+6165\\.26")
  cur_idx <- grep("^CUR=", res$lines)
  preview_lines <- if (length(cur_idx) > 0L) res$lines[seq(tail(cur_idx, 1L) + 1L, length(res$lines))] else res$lines
  expect_false(any(grepl("21\\.2973", preview_lines, perl = TRUE)))
})

test_that("collectcombine: layout(right) style(right) uses the rightmost layout and style", {
  res <- run_manual_example(
    c(
      collect_combine_styled_setup(),
      "collect combine new = c1 c2 c3 c4, layout(right) style(right)",
      'display "CUR=" s(current)',
      "collect preview"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "CUR"), "new")
  expect_manual_output_match(res, "first\\s+second\\s+third\\s+fourth")
  expect_manual_output_match(res, "21\\.2973")
  expect_manual_output_match(res, "187\\.9324")
})
