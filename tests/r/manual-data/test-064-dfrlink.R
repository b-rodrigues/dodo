# Stata 19 Data Management Reference Manual — frlink
# https://www.stata.com/manuals/dfrlink.pdf
#
# Example 1: A typical m:1 linkage
#   use persons
#   frame create txcounty
#   frame txcounty: use txcounty
#   frlink m:1 countyid, frame(txcounty)
#   generate relative_income = income / frval(txcounty, median_income)
#   summarize relative_income
# Example 3: A 1:1 linkage
#   use discharge1, clear
#   frame create discharge2
#   frame discharge2: use discharge2
#   frlink 1:1 patientid, frame(discharge2)
#   foreach v of varlist patientid-proc3code { ... frval ... }

test_that("dfrlink: manual example 1 creates an m:1 linkage and frval() ratio", {
  res <- run_manual_example(c(
    "use \"persons.dta\"",
    "frame create txcounty",
    "frame txcounty: use \"txcounty.dta\"",
    "frlink m:1 countyid, frame(txcounty)",
    "generate relative_income = income / frval(txcounty, median_income)",
    "summarize relative_income"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Median income in Texas counties\\)")
  expect_manual_output_match(res, "\\(all observations in frame default matched\\)")
  expect_manual_output_match(res, "relative_i~e\\s+20\\s+\\.5501545\\s+\\.1090887\\s+\\.352133\\s+\\.7038001")
})

test_that("dfrlink: manual example 3 creates a 1:1 linkage and reports changed values", {
  res <- run_manual_example(c(
    "use \"discharge1.dta\", clear",
    "frame create discharge2",
    "frame discharge2: use \"discharge2.dta\"",
    "frlink 1:1 patientid, frame(discharge2)",
    "foreach v of varlist patientid-proc3code {",
    "    quietly count if `v' != frval(discharge2, `v', discharge2)",
    "    if (r(N)!=0) {",
    "        display \"`v': \" r(N) \" value(s) changed\"",
    "    }",
    "}"
  ), data = c("discharge1", "discharge2"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(Fictional WA hospital discharges\\)")
  expect_manual_output_match(res, "\\(all observations in frame default matched\\)")
  expect_manual_output_match(res, "sex: 1 value\\(s\\) changed")
  expect_manual_output_match(res, "los: 1 value\\(s\\) changed")
  expect_manual_output_match(res, "billed: 1 value\\(s\\) changed")
  expect_manual_output_match(res, "diag1code: 1 value\\(s\\) changed")
  expect_manual_output_match(res, "diag2code: 1 value\\(s\\) changed")
})

test_that("dfrlink: R oracle verifies the linked values and updated variables", {
  person <- manual_read_df("persons")
  county <- manual_read_df("txcounty")
  rel <- person$income / county$median_income[match(person$countyid, county$countyid)]
  expect_equal(mean(rel), 0.5501545, tolerance = 1e-6)
  expect_equal(sd(rel), 0.1090887, tolerance = 1e-6)
  expect_equal(min(rel), 0.352133, tolerance = 1e-6)
  expect_equal(max(rel), 0.7038001, tolerance = 1e-6)

  d1 <- manual_read_df("discharge1")
  d2 <- manual_read_df("discharge2")
  changed <- vapply(names(d1), function(v) {
    sum(d1[[v]] != d2[[v]] | is.na(d1[[v]]) != is.na(d2[[v]]), na.rm = TRUE)
  }, integer(1))
  expect_equal(changed[changed > 0],
               c(sex = 1L, los = 1L, billed = 1L, diag1code = 1L, diag2code = 1L))
})
