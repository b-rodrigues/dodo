# Stata 19 Data Management Reference Manual — vl drop
# https://www.stata.com/manuals/dvldrop.pdf
#
# Remarks examples:
#   vl drop myname
#   vl drop vluncertain
#   vl clear, system
#   vl clear
#   vl drop (varlist)
#   vl modify mylist = mylist - (x8)
#   vl drop (x8), system
#   vl move (x8) vlother

test_that("dvldrop: manual example drops a user-defined variable list", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl create myname = (mpg weight)",
    "display \"BEFORE=\" \"$myname\"",
    "vl drop myname",
    "display \"AFTER=\" \"$myname\"",
    "vl create myname = (length)"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_match(manual_tag(res, "BEFORE"), "^mpg weight$")
  expect_equal(manual_tag(res, "AFTER"), "")
  expect_manual_output_match(res, "note: \\$myname initialized with 1 variable\\.")
})

test_that("dvldrop: manual example zeros a system-defined variable list", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "display \"BEFORE=\" \"$vluncertain\"",
    "vl drop vluncertain",
    "display \"AFTER=\" \"$vluncertain\"",
    "vl dir"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_match(manual_tag(res, "BEFORE"), "price")
  expect_match(manual_tag(res, "BEFORE"), "displacement")
  expect_equal(manual_tag(res, "AFTER"), "")
  expect_manual_output_match(res, "\\$vluncertain\\s+0")
})

test_that("dvldrop: manual example clears system lists but keeps user lists", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl create mylist = (mpg weight)",
    "vl clear, system",
    "vl dir",
    "display \"SYS=\" \"$vlcategorical\"",
    "display \"USER=\" \"$mylist\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "SYS"), "")
  expect_match(manual_tag(res, "USER"), "^mpg weight$")
  expect_manual_output_match(res, "\\$mylist\\s+2")
  expect_manual_output_no_match(res, "\\$vlcategorical")
})

test_that("dvldrop: manual example vl clear removes all variable lists", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl create mylist = (mpg weight)",
    "vl clear",
    "display \"USER=\" \"$mylist\"",
    "display \"SYS=\" \"$vlcontinuous\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "USER"), "")
  expect_equal(manual_tag(res, "SYS"), "")
})

test_that("dvldrop: manual example removes variables from lists and moves to vlother", {
  res <- run_manual_example(c(
    "clear",
    "set obs 5",
    "forvalues i = 1/8 {",
    "        generate x`i' = _n + `i'",
    "}",
    "vl set, nonotes",
    "vl create mylist = (x1 x2 x8)",
    "vl drop (x8)",
    "display \"ML1=\" \"$mylist\"",
    "vl create mylist2 = (x1 x8)",
    "vl modify mylist2 = mylist2 - (x8)",
    "display \"ML2=\" \"$mylist2\"",
    "vl drop (x8), system",
    "display \"SYS=\" \"$vluncertain\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "ML1"), "x1 x2")
  expect_equal(manual_tag(res, "ML2"), "x1")
  expect_manual_output_match(res, "note: 1 variable removed from \\$mylist2\\.")
  expect_false(grepl("\\bx8\\b", manual_tag(res, "SYS")))

  res2 <- run_manual_example(c(
    "clear",
    "set obs 5",
    "forvalues i = 1/8 {",
    "        generate x`i' = _n + `i'",
    "}",
    "vl set, nonotes",
    "vl move (x8) vlother",
    "display \"OTHER=\" \"$vlother\"",
    "display \"UNCERT=\" \"$vluncertain\""
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_match(manual_tag(res2, "OTHER"), "\\bx8\\b")
  expect_false(grepl("\\bx8\\b", manual_tag(res2, "UNCERT")))
})
