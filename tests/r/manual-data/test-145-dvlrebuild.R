# Stata 19 Data Management Reference Manual — vl rebuild
# https://www.stata.com/manuals/dvlrebuild.pdf
#
# Remarks examples:
#   drop varlist
#   vl drop (varlist)
#   vl rebuild
#   vl set, update
#   vl set, clear
#   vl create myfactors = (x1 x2 x3)
#   vl create mycontinuous = (c1 c2 c3 c4 c5)
#   vl substitute myinteraction = i.myfactors##c.mycontinuous
#   vl modify mycontinuous = mycontinuous - (c3)
#   vl rebuild
#   char list

test_that("dvlrebuild: manual example updates a substitute list after vl modify", {
  res <- run_manual_example(c(
    "clear",
    "set obs 5",
    "forvalues i = 1/3 {",
    "        generate x`i' = `i'",
    "}",
    "forvalues i = 1/5 {",
    "        generate c`i' = `i'",
    "}",
    "vl create myfactors = (x1 x2 x3)",
    "vl create mycontinuous = (c1 c2 c3 c4 c5)",
    "vl substitute myinteraction = i.myfactors##c.mycontinuous",
    "display \"BEFORE=\" \"$myinteraction\"",
    "vl modify mycontinuous = mycontinuous - (c3)",
    "display \"STALE=\" \"$myinteraction\"",
    "vl rebuild",
    "display \"AFTER=\" \"$myinteraction\"",
    "char list"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  before <- manual_tag(res, "BEFORE")
  stale <- manual_tag(res, "STALE")
  after <- manual_tag(res, "AFTER")
  expect_match(before, "i\\.x1 i\\.x2 i\\.x3")
  expect_match(before, "c1 c2 c3 c4 c5")
  expect_match(before, "i\\.x1#c\\.c3")
  expect_equal(stale, before)
  expect_false(grepl("c3", after))
  expect_match(after, "i\\.x1#c\\.c1")
  expect_match(after, "i\\.x3#c\\.c5")
  expect_manual_output_match(res, "Rebuilding vl macros \\.\\.\\.")
  expect_manual_output_match(res, "vl|_dta")
})

test_that("dvlrebuild: manual example rebuilds after dropping variables", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "drop gear_ratio",
    "display \"RC=\" _rc"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  # Drop succeeds on its own.
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "RC"), 0)

  res2 <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "drop gear_ratio",
    "vl list"
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_false(identical(res2$status, 0L))
  expect_manual_output_match(res2, "variable gear_ratio not found")
  expect_manual_output_match(res2, "Run vl rebuild to rebuild vl macros\\.")
  expect_manual_output_match(res2, "r\\(111\\)")

  res3 <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "drop gear_ratio",
    "vl rebuild",
    "display \"CONT=\" \"$vlcontinuous\""
  ))
  on.exit(unlink(res3$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res3$status, 0L, info = res3$output)
  expect_manual_output_match(res3, "Rebuilding vl macros \\.\\.\\.")
  expect_false(grepl("gear_ratio", manual_tag(res3, "CONT")))
  expect_match(manual_tag(res3, "CONT"), "headroom")
})

test_that("dvlrebuild: manual example restores lists after save and reload", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl create mylist = (mpg weight)",
    "save vlauto, replace",
    "use vlauto, clear",
    "vl rebuild",
    "vl dir",
    "display \"USER=\" \"$mylist\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file vlauto\\.dta saved")
  expect_manual_output_match(res, "Rebuilding vl macros \\.\\.\\.")
  expect_manual_output_match(res, "\\$vlcategorical\\s+2")
  expect_manual_output_match(res, "\\$mylist\\s+2")
  expect_equal(manual_tag(res, "USER"), "mpg weight")
})
