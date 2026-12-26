# Stata 19 Data Management Reference Manual — frget
# https://www.stata.com/manuals/dfrget.pdf
#
# Remarks and examples use people and uscounties; the same linkage is shown
# with the Stata Press example datasets persons and txcounty in frlink
# example 1:
#   use persons
#   frame create txcounty
#   frame txcounty: use txcounty
#   frlink m:1 countyid, frame(txcounty)
#   frget median_income, from(txcounty)
#   frget medinc = median_income, from(txcounty)
# and the manual documents copies, renaming, automatic omission of the match
# variable, prefix(), and the r(dups) error for existing variables.

frget_setup <- c(
  "use \"persons.dta\"",
  "frame create txcounty",
  "frame txcounty: use \"txcounty.dta\"",
  "frlink m:1 countyid, frame(txcounty)"
)

test_that("dfrget: manual example copies median_income from the linked frame", {
  res <- run_manual_example(c(
    frget_setup,
    "frget median_income, from(txcounty)",
    "display \"K=\" r(k)",
    "display \"NEW=\" r(newlist)",
    "display \"SRC=\" r(srclist)",
    "list personid countyid income median_income in 1/5"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+5\\s+30818\\s+43788")
  expect_manual_output_match(res, "2\\s+3\\s+30752\\s+72785")
  expect_manual_output_match(res, "3\\s+2\\s+29673\\s+56732")
  expect_identical(manual_num(res, "K"), 1)
  expect_identical(manual_tag(res, "NEW"), "median_income")
  expect_identical(manual_tag(res, "SRC"), "median_income")
})

test_that("dfrget: manual example renames the copied variable to medinc", {
  res <- run_manual_example(c(
    frget_setup,
    "frget medinc = median_income, from(txcounty)",
    "display \"K=\" r(k)",
    "display \"NEW=\" r(newlist)",
    "display \"SRC=\" r(srclist)",
    "list personid medinc in 1/5"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\s+43788")
  expect_manual_output_match(res, "2\\s+72785")
  expect_manual_output_match(res, "3\\s+56732")
  expect_identical(manual_num(res, "K"), 1)
  expect_identical(manual_tag(res, "NEW"), "medinc")
  expect_identical(manual_tag(res, "SRC"), "median_income")
})

test_that("dfrget: manual example omits the match variable when copying *", {
  res <- run_manual_example(c(
    frget_setup,
    "frget *, from(txcounty)",
    "display \"K=\" r(k)",
    "display \"NEW=\" r(newlist)",
    "list personid countyid median_income in 1/5"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_num(res, "K"), 1)
  expect_identical(manual_tag(res, "NEW"), "median_income")
  expect_manual_output_match(res, "1\\s+5\\s+43788")
  expect_manual_output_match(res, "2\\s+3\\s+72785")
})

test_that("dfrget: manual example reports duplicate variables, then prefix() resolves it", {
  res <- run_manual_example(c(
    frget_setup,
    "frget median_income, from(txcounty)",
    "frget *, from(txcounty)"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "variable median_income already defined")
  expect_manual_output_match(res, "r\\(110\\)")

  res2 <- run_manual_example(c(
    frget_setup,
    "frget *, from(txcounty) prefix(c_)",
    "list personid c_median_income in 1/5"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "1\\s+43788")
  expect_manual_output_match(res2, "2\\s+72785")
})

test_that("dfrget: R oracle verifies the linked county incomes and relative income", {
  person <- manual_read_df("persons")
  county <- manual_read_df("txcounty")
  expect_equal(dim(person), c(20L, 3L))
  expect_equal(dim(county), c(8L, 2L))
  matched <- county$median_income[match(person$countyid, county$countyid)]
  expect_equal(matched[c(1, 2, 3)], c(43788, 72785, 56732))
  rel <- person$income / matched
  expect_equal(mean(rel, na.rm = TRUE), 0.5501545, tolerance = 1e-6)
  expect_equal(sd(rel, na.rm = TRUE), 0.1090887, tolerance = 1e-6)
  expect_equal(min(rel, na.rm = TRUE), 0.352133, tolerance = 1e-6)
  expect_equal(max(rel, na.rm = TRUE), 0.7038001, tolerance = 1e-6)
})
