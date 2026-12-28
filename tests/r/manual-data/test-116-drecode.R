# Stata 19 Data Management Reference Manual — recode
# https://www.stata.com/manuals/drecode.pdf
#
# Example 1:
#   use "recodexmpl.dta"
#   label list pparty
#   recode polpref (1 5 11 = 1 left) (2 3 = 2 center) (4 6/10 12 = 3 right), gen(polpref3)
#   tabulate polpref polpref3
#
# Remarks examples cover min/max, missing-value rules, subsets, copy, and
# otherwise rules.

test_that("drecode: manual example 1 recodes Dutch party preferences", {
  res <- run_manual_example(
    c(
      "use \"recodexmpl.dta\"",
      "label list pparty",
      "recode polpref (1 5 11 = 1 left) (2 3 = 2 center) (4 6/10 12 = 3 right), gen(polpref3)",
      "tabulate polpref polpref3"
    ),
    data = c("recodexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "pparty:")
  expect_manual_output_match(res, "1\\s+pvda")
  expect_manual_output_match(res, "2\\s+cda")
  expect_manual_output_match(res, "3\\s+d66")
  expect_manual_output_match(res, "4\\s+vvd")
  expect_manual_output_match(res, "5\\s+groenlinks")
  expect_manual_output_match(res, "6\\s+sgp")
  expect_manual_output_match(res, "7\\s+rpf")
  expect_manual_output_match(res, "8\\s+gpv")
  expect_manual_output_match(res, "9\\s+aov")
  expect_manual_output_match(res, "10\\s+unie55")
  expect_manual_output_match(res, "11\\s+sp")
  expect_manual_output_match(res, "12\\s+cd")
  expect_manual_output_match(res, "\\(2,020 differences between polpref and polpref3\\)")
  expect_manual_output_match(res, "pvda\\s+622\\s+0\\s+0\\s+622")
  expect_manual_output_match(res, "cda\\s+0\\s+525\\s+0\\s+525")
  expect_manual_output_match(res, "d66\\s+0\\s+634\\s+0\\s+634")
  expect_manual_output_match(res, "vvd\\s+0\\s+0\\s+930\\s+930")
  expect_manual_output_match(res, "groenlinks\\s+199\\s+0\\s+0\\s+199")
  expect_manual_output_match(res, "sgp\\s+0\\s+0\\s+54\\s+54")
  expect_manual_output_match(res, "rpf\\s+0\\s+0\\s+63\\s+63")
  expect_manual_output_match(res, "gpv\\s+0\\s+0\\s+30\\s+30")
  expect_manual_output_match(res, "aov\\s+0\\s+0\\s+17\\s+17")
  expect_manual_output_match(res, "unie55\\s+0\\s+0\\s+23\\s+23")
  expect_manual_output_match(res, "sp\\s+45\\s+0\\s+0\\s+45")
  expect_manual_output_match(res, "cd\\s+0\\s+0\\s+25\\s+25")
  expect_manual_output_match(res, "Total\\s+866\\s+1,159\\s+1,142\\s+3,167")
})

test_that("drecode: manual min/max recodes agree with irecode, min, and clip", {
  res <- run_manual_example(c(
    "clear",
    "input age inc",
    "5 5000",
    "15 10000",
    "25 200000",
    "55 300000",
    "end",
    "recode age (0/9=1) (10/19=2) (20/29=3) (30/39=4) (40/49=5) (50/max=6), gen(iage)",
    "generate iage2 = 1 + irecode(age,9,19,29,39,49)",
    "generate iage3 = min(6, 1+int(age/10))",
    "assert iage == iage2",
    "assert iage == iage3",
    "recode inc (min/10000 = 10000) (200000/max = 200000), gen(ninc)",
    "generate ninc2 = max(min(inc,200000),10000)",
    "generate ninc3 = clip(inc,10000,200000)",
    "assert ninc == ninc2",
    "assert ninc == ninc3",
    "display \"IAGE_OK\"",
    "list age iage inc ninc"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "IAGE_OK")
  expect_manual_output_match(res, "1\\.\\s+5\\s+1\\s+5000\\s+10000")
  expect_manual_output_match(res, "2\\.\\s+15\\s+2\\s+10000\\s+10000")
  expect_manual_output_match(res, "3\\.\\s+25\\s+3\\s+200000\\s+200000")
  expect_manual_output_match(res, "4\\.\\s+55\\s+6\\s+300000\\s+200000")
})

test_that("drecode: manual missing-value recodes agree with cond and mvdecode", {
  res <- run_manual_example(c(
    "clear",
    "input x",
    "1",
    "8",
    "9",
    ".",
    "end",
    "recode x (.=9), gen(X)",
    "generate X2 = cond(x==., 9, x)",
    "assert X == X2",
    "recode x (9=.a) (8=.), gen(z)",
    "generate z2 = cond(x==9, .a, cond(x==8, ., x))",
    "assert z == z2",
    "count if X == 9",
    "count if z == .a",
    "count if z == ."
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*1\\s*$")
  expect_manual_output_match(res, "^\\s*2\\s*$")
})

test_that("drecode: manual otherwise rule separates nonmissing and missing values", {
  res <- run_manual_example(c(
    "clear",
    "input x",
    "1",
    "2",
    "3",
    ".",
    ".a",
    "end",
    "recode x (1=2) (2=1) (nonmissing=3) (missing=.), gen(z)",
    "count if z == 1",
    "count if z == 2",
    "count if z == 3",
    "count if z == .",
    "recode x (1=2) (2=1) (.=.) (nonmissing=3) (missing=.a), gen(z2)",
    "count if z2 == .",
    "count if z2 == .a"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*1\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s*$")
  expect_manual_output_match(res, "^\\s*2\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s*$")
  expect_manual_output_match(res, "^\\s*1\\s*$")
})

test_that("drecode: R oracle confirms the recodexmpl party counts", {
  d <- manual_read_df("recodexmpl")
  expect_equal(nrow(d), 3354L)
  expect_equal(sum(!is.na(d$polpref)), 3167L)
  expect_equal(as.numeric(table(d$polpref)[1:12]),
               c(622, 525, 634, 930, 199, 54, 63, 30, 17, 23, 45, 25))
  rec <- rep(NA_integer_, nrow(d))
  rec[d$polpref %in% c(1, 5, 11)] <- 1L
  rec[d$polpref %in% c(2, 3)] <- 2L
  rec[d$polpref %in% c(4, 6:10, 12)] <- 3L
  expect_equal(as.numeric(table(rec)), c(866, 1159, 1142))
  expect_equal(sum(rec != d$polpref, na.rm = TRUE), 2020L)
})
