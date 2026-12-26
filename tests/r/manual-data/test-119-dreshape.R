# Stata 19 Data Management Reference Manual — reshape
# https://www.stata.com/manuals/dreshape.pdf
#
# Example 1:
#   use "reshape1.dta"
#   list
#   reshape long inc ue, i(id) j(year)
#   list, sep(3)
#   reshape wide inc ue, i(id) j(year)
#   list
#
# Example 2: reshape2.dta id not unique (r(9))
# Example 3: reshapexp1.dta year not unique within id (r(9), reshape error)
# Example 4: reshape6.dta unmentioned ue not constant within id (r(9))
# Example 5: forgetting ue leaves ue80/ue81/ue82 unchanged

test_that("dreshape: manual example 1 reshapes inc and ue long then wide", {
  res <- run_manual_example(
    c(
      "use \"reshape1.dta\"",
      "list",
      "reshape long inc ue, i(id) j(year)",
      "list, sep(3)",
      "reshape wide inc ue, i(id) j(year)",
      "list"
    ),
    data = c("reshape1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+0\\s+5000\\s+5500\\s+6000\\s+0\\s+1\\s+0")
  expect_manual_output_match(res, "2\\.\\s+2\\s+1\\s+2000\\s+2200\\s+3300\\s+1\\s+0\\s+0")
  expect_manual_output_match(res, "3\\.\\s+3\\s+0\\s+3000\\s+2000\\s+1000\\s+0\\s+0\\s+1")
  expect_manual_output_match(res, "\\(j = 80 81 82\\)")
  expect_manual_output_match(res, "Number of observations\\s+3\\s+->\\s+9")
  expect_manual_output_match(res, "Number of variables\\s+8\\s+->\\s+5")
  expect_manual_output_match(res, "inc80 inc81 inc82\\s+->\\s+inc")
  expect_manual_output_match(res, "ue80 ue81 ue82\\s+->\\s+ue")
  expect_manual_output_match(res, "1\\.\\s+1\\s+80\\s+5000\\s+0\\s+0")
  expect_manual_output_match(res, "2\\.\\s+1\\s+81\\s+5500\\s+1\\s+0")
  expect_manual_output_match(res, "3\\.\\s+1\\s+82\\s+6000\\s+0\\s+0")
  expect_manual_output_match(res, "4\\.\\s+2\\s+80\\s+2000\\s+1\\s+1")
  expect_manual_output_match(res, "5\\.\\s+2\\s+81\\s+2200\\s+0\\s+1")
  expect_manual_output_match(res, "6\\.\\s+2\\s+82\\s+3300\\s+0\\s+1")
  expect_manual_output_match(res, "7\\.\\s+3\\s+80\\s+3000\\s+0\\s+0")
  expect_manual_output_match(res, "8\\.\\s+3\\s+81\\s+2000\\s+0\\s+0")
  expect_manual_output_match(res, "9\\.\\s+3\\s+82\\s+1000\\s+1\\s+0")
  expect_manual_output_match(res, "Number of observations\\s+9\\s+->\\s+3")
  expect_manual_output_match(res, "Number of variables\\s+5\\s+->\\s+8")
  expect_manual_output_match(res, "inc\\s+->\\s+inc80 inc81 inc82")
  expect_manual_output_match(res, "ue\\s+->\\s+ue80 ue81 ue82")
  expect_manual_output_match(res, "1\\.\\s+1\\s+5000\\s+0\\s+5500\\s+1\\s+6000\\s+0\\s+0")
  expect_manual_output_match(res, "2\\.\\s+2\\s+2000\\s+1\\s+2200\\s+0\\s+3300\\s+0\\s+1")
  expect_manual_output_match(res, "3\\.\\s+3\\s+3000\\s+0\\s+2000\\s+0\\s+1000\\s+1\\s+0")
})

test_that("dreshape: manual example 2 rejects nonunique id in wide data", {
  res <- run_manual_example(
    c(
      "use \"reshape2.dta\", clear",
      "list",
      "reshape long inc, i(id) j(year)"
    ),
    data = c("reshape2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "variable id does not uniquely identify the observations")
  expect_manual_output_match(res, "r\\(9\\)")
  expect_manual_output_match(res, "4\\.\\s+2\\s+0\\s+2400\\s+2500\\s+2400")
})

test_that("dreshape: manual example 3 detects repeated j within i in long data", {
  res <- run_manual_example(
    c(
      "use \"reshapexp1.dta\", clear",
      "list",
      "reshape wide inc, i(id) j(year)"
    ),
    data = c("reshapexp1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "values of variable year not unique within id")
  expect_manual_output_match(res, "r\\(9\\)")
  expect_manual_output_match(res, "2\\.\\s+1\\s+81\\s+0\\s+5500")
  expect_manual_output_match(res, "3\\.\\s+1\\s+81\\s+0\\s+5400")
})

test_that("dreshape: manual example 4 rejects unmentioned varying variable ue", {
  res <- run_manual_example(
    c(
      "use \"reshape6.dta\", clear",
      "list in 1/4",
      "reshape wide inc, i(id) j(year)"
    ),
    data = c("reshape6")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "variable ue not constant within id")
  expect_manual_output_match(res, "r\\(9\\)")
  expect_manual_output_match(res, "1\\.\\s+1\\s+80\\s+0\\s+5000\\s+0")
  expect_manual_output_match(res, "2\\.\\s+1\\s+81\\s+0\\s+5500\\s+1")
})

test_that("dreshape: manual example 5 leaves unmentioned ue80/ue81/ue82 in place", {
  res <- run_manual_example(
    c(
      "use \"reshape1.dta\", clear",
      "reshape long inc, i(id) j(year)",
      "list, sep(3)"
    ),
    data = c("reshape1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of variables\\s+8\\s+->\\s+7")
  expect_manual_output_match(res, "1\\.\\s+1\\s+80\\s+5000\\s+0\\s+0\\s+1\\s+0")
  expect_manual_output_match(res, "9\\.\\s+3\\s+82\\s+1000\\s+0\\s+0\\s+0\\s+1")
})

test_that("dreshape: R oracle confirms reshape1 starting values", {
  d <- manual_read_df("reshape1")
  expect_equal(nrow(d), 3L)
  expect_equal(names(d), c("id", "sex", "inc80", "inc81", "inc82", "ue80", "ue81", "ue82"))
  expect_equal(d$inc80, c(5000, 2000, 3000))
  expect_equal(d$ue82, c(0, 0, 1))
})
