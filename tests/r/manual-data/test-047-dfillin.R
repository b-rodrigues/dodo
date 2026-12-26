# Stata 19 Data Management Reference Manual — fillin
# https://www.stata.com/manuals/dfillin.pdf
#
# Example 1:
#   use "fillin1.dta"
#   list
#   fillin sex race age_group
#   list, sepby(sex)

test_that("dfillin: manual example 1 fills missing combinations with _fillin", {
  res <- run_manual_example(
    c(
      "use \"fillin1.dta\"",
      "list",
      "fillin sex race age_group",
      "list, sepby(sex)"
    ),
    data = c("fillin1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+female\\s+white\\s+20-24\\s+20393\\s+14\\.5")
  expect_manual_output_match(res, "2\\.\\s+male\\s+white\\s+25-29\\s+32750\\s+12\\.7")
  expect_manual_output_match(res, "3\\.\\s+female\\s+black\\s+30-34\\s+39399\\s+14\\.2")
  expect_manual_output_match(res, "1\\.\\s+female\\s+white\\s+20-24\\s+20393\\s+14\\.5\\s+0")
  expect_manual_output_match(res, "2\\.\\s+female\\s+white\\s+25-29\\s+\\.\\s+\\.\\s+1")
  expect_manual_output_match(res, "12\\.\\s+male\\s+black\\s+30-34\\s+\\.\\s+\\.\\s+1")
})

test_that("dfillin: R oracle reproduces the 2x2x3 expansion of fillin1", {
  d <- manual_read_df("fillin1")
  expect_equal(nrow(d), 3L)
  expect_equal(names(d), c("sex", "race", "age_group", "x1", "x2"))
  expect_equal(d$x1, c(20393, 32750, 39399))
  expect_equal(d$x2, c(14.5, 12.7, 14.2))
  expect_equal(nrow(expand.grid(sex = unique(d$sex), race = unique(d$race),
                                age_group = unique(d$age_group))), 12L)
  expect_equal(12L - nrow(d), 9L)
})
