# Stata 19 Data Management Reference Manual — dpctile
# https://www.stata.com/manuals/dpctile.pdf
#
#   use "auto.dta"
#   pctile pct = mpg, nq(10)
#   list pct in 1/10
#   drop pct
#   pctile pct = mpg, nq(10) genp(percent)
#   list percent pct in 1/10
#   summarize mpg, detail
#   drop pct percent
#   pctile pct = mpg [w=weight], nq(10) genp(percent)
#   list percent pct in 1/10
#   use "bp1,.dta", clear
#   list
#   xtile quart = bp, nq(4)
#   list bp quart, sepby(quart)
#   pctile pct = bp, nq(4) genp(percent)
#   list bp quart percent pct, sepby(quart)
#   input class
#   xtile category = bp, cutpoints(class)
#   list bp class category, sepby(category)

test_that("dpctile: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "pctile pct = mpg, nq(10)",
      "list pct in 1/10",
      "drop pct",
      "pctile pct = mpg, nq(10) genp(percent)",
      "list percent pct in 1/10",
      "summarize mpg, detail",
      "drop pct percent",
      "pctile pct = mpg [w=weight], nq(10) genp(percent)",
      "list percent pct in 1/10",
      "use \"bp1,.dta\", clear",
      "list",
      "xtile quart = bp, nq(4)",
      "list bp quart, sepby(quart)",
      "pctile pct = bp, nq(4) genp(percent)",
      "list bp quart percent pct, sepby(quart)",
      "input class",
      "xtile category = bp, cutpoints(class)",
      "list bp class category, sepby(category)"
    )
    , data = c("bp1,")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dpctile: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

