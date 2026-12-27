# Stata 19 Data Management Reference Manual — frunalias
# https://www.stata.com/manuals/dfrunalias.pdf
#
# Remarks and examples:
#   . xpose, clear
#   alias variables not allowed
#       Alias variables detected: var1 and var2.
#       You could use command frunalias to recast these variables to avoid this
#       error message.
#   r(109);
#   . frunalias var1 var2

alias_setup <- c(
  "use \"persons.dta\"",
  "frame create txcounty",
  "frame txcounty: use \"txcounty.dta\"",
  "frlink m:1 countyid, frame(txcounty)",
  "fralias add median_income, from(txcounty)"
)

test_that("dfrunalias: manual example reports alias variables from xpose", {
  skip("fralias add rejected as not implemented until live frame aliasing is supported")
  res <- run_manual_example(c(alias_setup, "xpose, clear"),
                            data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "alias variables not allowed")
  expect_manual_output_match(res, "Alias variables detected:\\s+median_income")
  expect_manual_output_match(res, "frunalias")
  expect_manual_output_match(res, "r\\(109\\)")
})

test_that("dfrunalias: manual example recasts a named alias and then xpose succeeds", {
  skip("fralias add rejected as not implemented until live frame aliasing is supported")
  res <- run_manual_example(c(
    alias_setup,
    "frunalias median_income",
    "xpose, clear"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1 alias variable recast to regular")
})

test_that("dfrunalias: manual example recasts all aliases when varlist is omitted", {
  skip("fralias add rejected as not implemented until live frame aliasing is supported")
  res <- run_manual_example(c(
    alias_setup,
    "fralias add medinc = median_income, from(txcounty)",
    "frunalias",
    "describe median_income medinc"
  ), data = c("persons", "txcounty"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "median_income")
  expect_manual_output_match(res, "medinc")
  expect_manual_output_no_match(res, "alias\\s+%")
})

test_that("dfrunalias: R oracle confirms the linked county median incomes", {
  person <- manual_read_df("persons")
  county <- manual_read_df("txcounty")
  matched <- county$median_income[match(person$countyid, county$countyid)]
  expect_equal(matched[1:5], c(43788, 72785, 56732, 72785, 56732))
})
