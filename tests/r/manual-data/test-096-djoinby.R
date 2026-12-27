# Stata 19 Data Management Reference Manual — joinby
# https://www.stata.com/manuals/djoinby.pdf
#
# Example 1:
#   use "child.dta"
#   describe
#   list
#   use "parent.dta"
#   describe
#   list, sep(0)
#   joinby family_id using "child.dta"
#   describe
#   list, sepby(family_id) abbrev(12)

test_that("djoinby: manual example 1 describes and lists the two source datasets", {
  res <- run_manual_example(
    c(
      "use \"child.dta\"",
      "describe",
      "list",
      "use \"parent.dta\"",
      "describe",
      "list, sep(0)"
    ),
    data = c("child", "parent")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+5\\s+Data on Children")
  expect_manual_output_match(res, "Observations:\\s+6\\s+Data on Parents")
  expect_manual_output_match(res, "1025\\s+3\\s+11\\s+320")
  expect_manual_output_match(res, "1027\\s+5\\s+15\\s+210")
  expect_manual_output_match(res, "1030\\s+10\\s+39\\s+600")
  expect_manual_output_match(res, "1030\\s+15\\s+32\\s+684")
})

test_that("djoinby: manual example 1 forms all pairwise within family groups", {
  res <- run_manual_example(
    c(
      "use \"parent.dta\"",
      "joinby family_id using \"child.dta\"",
      "describe",
      "list, sepby(family_id) abbrev(12)",
      "display \"N=\" _N"
    ),
    data = c("child", "parent")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+8\\s+Data on Parents")
  expect_manual_output_match(res, "Variables:\\s+6")
  expect_manual_output_match(res, "1025\\s+11\\s+20\\s+643\\s+3\\s+320")
  expect_manual_output_match(res, "1025\\s+11\\s+20\\s+643\\s+4\\s+275")
  expect_manual_output_match(res, "1025\\s+12\\s+27\\s+721\\s+1\\s+300")
  expect_manual_output_match(res, "1025\\s+12\\s+27\\s+721\\s+3\\s+320")
  expect_manual_output_match(res, "1025\\s+12\\s+27\\s+721\\s+4\\s+275")
  expect_manual_output_match(res, "1026\\s+13\\s+30\\s+760\\s+2\\s+280")
  expect_manual_output_match(res, "1026\\s+14\\s+26\\s+668\\s+2\\s+280")
  expect_identical(manual_num(res, "N"), 8)
  # Family 1027 is only in child and 1030 only in parent; both are dropped.
  expect_manual_output_no_match(res, "1027")
  expect_manual_output_no_match(res, "1030")
})

test_that("djoinby: R oracle reproduces the manual pairwise join", {
  child <- manual_read_df("child")
  parent <- manual_read_df("parent")
  expect_equal(nrow(child), 5L)
  expect_equal(nrow(parent), 6L)
  joined <- merge(parent, child, by = "family_id")
  expect_equal(nrow(joined), 8L)
  expect_true(all(joined$family_id %in% c(1025, 1026)))
  expect_equal(sort(joined$x1.x), c(20, 20, 20, 26, 27, 27, 27, 30))
  expect_equal(sort(joined$x1.y), c(10, 10, 11, 11, 12, 12, 13, 13))
  expect_equal(sort(joined$parent_id), c(11, 11, 11, 12, 12, 12, 13, 14))
})
