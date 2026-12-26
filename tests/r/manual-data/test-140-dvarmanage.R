# Stata 19 Data Management Reference Manual — varmanage
# https://www.stata.com/manuals/dvarmanage.pdf
#
# Syntax:
#   varmanage
#
# varmanage opens the Variables Manager; in the headless test harness it should
# be accepted without altering the dataset in memory.

test_that("dvarmanage: manual syntax opens the manager without changing data", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "varmanage",
    "display \"N=\" _N",
    "describe make"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "N"), 74)
  expect_manual_output_match(res, "make\\s+str18\\s+%-18s\\s+Make and model")
})
