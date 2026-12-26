# Stata 19 Data Management Reference Manual — pctile
# https://www.stata.com/manuals/dpctile.pdf
#
# pctile examples:
#   use "auto.dta"
#   pctile pct = mpg, nq(10)
#   list pct in 1/10
#   drop pct
#   pctile pct = mpg, nq(10) genp(percent)
#   list percent pct in 1/10
#   drop pct percent
#   pctile pct = mpg [w=weight], nq(10) genp(percent)
#   list percent pct in 1/10
#
# xtile examples:
#   use "bp1.dta", clear
#   xtile quart = bp, nq(4)
#   list bp quart, sepby(quart)
#   pctile pct = bp, nq(4) genp(percent)
#   list bp quart percent pct, sepby(quart)
#   input class ...
#   xtile category = bp, cutpoints(class)
#   list bp class category, sepby(category)
#
#   use "bp2.dta", clear
#   pctile pct = bp if case==0, nq(4)
#   list pct in 1/4
#   xtile category = bp, cutpoints(pct)
#   gsort -case bp
#   list bp case category in 1/11, sepby(category)

test_that("dpctile: manual example computes unweighted and weighted mpg deciles", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "pctile pct = mpg, nq(10)",
    "list pct in 1/10",
    "drop pct",
    "pctile pct = mpg, nq(10) genp(percent)",
    "list percent pct in 1/10",
    "drop pct percent",
    "pctile pct = mpg [w=weight], nq(10) genp(percent)",
    "list percent pct in 1/10"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+14\\s*$")
  expect_manual_output_match(res, "2\\.\\s+17\\s*$")
  expect_manual_output_match(res, "3\\.\\s+18\\s*$")
  expect_manual_output_match(res, "4\\.\\s+19\\s*$")
  expect_manual_output_match(res, "5\\.\\s+20\\s*$")
  expect_manual_output_match(res, "10\\.\\s+\\.\\s*$")
  expect_manual_output_match(res, "1\\.\\s+10\\s+14")
  expect_manual_output_match(res, "5\\.\\s+50\\s+20")
  expect_manual_output_match(res, "9\\.\\s+90\\s+29")
  expect_manual_output_match(res, "10\\.\\s+\\.\\s+\\.\\s*$")
  expect_manual_output_match(res, "\\(analytic weights assumed\\)")
  expect_manual_output_match(res, "2\\.\\s+20\\s+16")
  expect_manual_output_match(res, "3\\.\\s+30\\s+17")
  expect_manual_output_match(res, "4\\.\\s+40\\s+18")
  expect_manual_output_match(res, "5\\.\\s+50\\s+19")
  expect_manual_output_match(res, "7\\.\\s+70\\s+22")
  expect_manual_output_match(res, "8\\.\\s+80\\s+24")
  expect_manual_output_match(res, "9\\.\\s+90\\s+28")
})

test_that("dpctile: manual example computes xtile quartiles of bp", {
  res <- run_manual_example(
    c(
      "use \"bp1.dta\", clear",
      "list",
      "xtile quart = bp, nq(4)",
      "list bp quart, sepby(quart)",
      "pctile pct = bp, nq(4) genp(percent)",
      "list bp quart percent pct, sepby(quart)"
    ),
    data = c("bp1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+98\\s+1\\s*$")
  expect_manual_output_match(res, "2\\.\\s+100\\s+1\\s*$")
  expect_manual_output_match(res, "3\\.\\s+104\\s+1\\s*$")
  expect_manual_output_match(res, "4\\.\\s+110\\s+2\\s*$")
  expect_manual_output_match(res, "8\\.\\s+120\\s+2\\s*$")
  expect_manual_output_match(res, "9\\.\\s+125\\s+3\\s*$")
  expect_manual_output_match(res, "10\\.\\s+130\\s+4\\s*$")
  expect_manual_output_match(res, "11\\.\\s+132\\s+4\\s*$")
  expect_manual_output_match(res, "1\\.\\s+98\\s+1\\s+25\\s+104")
  expect_manual_output_match(res, "2\\.\\s+100\\s+1\\s+50\\s+120")
  expect_manual_output_match(res, "3\\.\\s+104\\s+1\\s+75\\s+125")
  expect_manual_output_match(res, "4\\.\\s+110\\s+2\\s+\\.\\s+\\.\\s*$")
})

test_that("dpctile: manual example uses cutpoints() with input class values", {
  res <- run_manual_example(
    c(
      "use \"bp1.dta\", clear",
      "input class",
      "100",
      "110",
      "120",
      "130",
      "end",
      "xtile category = bp, cutpoints(class)",
      "list bp class category, sepby(category)"
    ),
    data = c("bp1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+98\\s+100\\s+1\\s*$")
  expect_manual_output_match(res, "2\\.\\s+100\\s+110\\s+1\\s*$")
  expect_manual_output_match(res, "3\\.\\s+104\\s+120\\s+2\\s*$")
  expect_manual_output_match(res, "4\\.\\s+110\\s+130\\s+2\\s*$")
  expect_manual_output_match(res, "5\\.\\s+120\\s+\\.\\s+3\\s*$")
  expect_manual_output_match(res, "8\\.\\s+120\\s+\\.\\s+3\\s*$")
  expect_manual_output_match(res, "9\\.\\s+125\\s+\\.\\s+4\\s*$")
  expect_manual_output_match(res, "10\\.\\s+130\\s+\\.\\s+4\\s*$")
  expect_manual_output_match(res, "11\\.\\s+132\\s+\\.\\s+5\\s*$")
})

test_that("dpctile: manual example uses percentiles of controls on bp2", {
  res <- run_manual_example(
    c(
      "use \"bp2.dta\", clear",
      "list in 1/11, sep(4)",
      "pctile pct = bp if case==0, nq(4)",
      "list pct in 1/4",
      "xtile category = bp, cutpoints(pct)",
      "gsort -case bp",
      "list bp case category in 1/11, sepby(category)"
    ),
    data = c("bp2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+104\\s*$")
  expect_manual_output_match(res, "2\\.\\s+117\\s*$")
  expect_manual_output_match(res, "3\\.\\s+124\\s*$")
  expect_manual_output_match(res, "4\\.\\s+\\.\\s*$")
  expect_manual_output_match(res, "1\\.\\s+98\\s+1\\s+1\\s*$")
  expect_manual_output_match(res, "2\\.\\s+100\\s+1\\s+1\\s*$")
  expect_manual_output_match(res, "3\\.\\s+104\\s+1\\s+1\\s*$")
  expect_manual_output_match(res, "4\\.\\s+110\\s+1\\s+2\\s*$")
  expect_manual_output_match(res, "5\\.\\s+120\\s+1\\s+3\\s*$")
  expect_manual_output_match(res, "8\\.\\s+120\\s+1\\s+3\\s*$")
  expect_manual_output_match(res, "9\\.\\s+125\\s+1\\s+4\\s*$")
  expect_manual_output_match(res, "11\\.\\s+132\\s+1\\s+4\\s*$")
})

test_that("dpctile: R oracle confirms bp1 and bp2 values", {
  bp1 <- manual_read_df("bp1")
  expect_equal(bp1$bp, c(98, 100, 104, 110, 120, 120, 120, 120, 125, 130, 132))
  expect_equal(unname(quantile(bp1$bp, c(.25, .5, .75), type = 2)),
               c(104, 120, 125))
  bp2 <- manual_read_df("bp2")
  expect_equal(bp2$case[1:11], rep(1, 11))
  expect_equal(bp2$bp[1:11], c(98, 100, 104, 110, 120, 120, 120, 120, 125, 130, 132))
  expect_true(any(bp2$case == 0))
})
