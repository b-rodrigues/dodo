# Stata 19 Data Management Reference Manual — lookfor
# https://www.stata.com/manuals/dlookfor.pdf
#
# Example 1:
#   use "nlswork.dta"
#   lookfor code
#   lookfor married
#   lookfor gnp
#
# Example 2:
#   lookfor code married
#   lookfor "never married"

test_that("dlookfor: manual example 1 finds code, married, and gnp", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "lookfor code",
      "lookfor married",
      "lookfor gnp"
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "idcode\\s+int\\s+%8\\.0g\\s+NLS ID")
  expect_manual_output_match(res, "ind_code\\s+byte\\s+%8\\.0g\\s+Industry of employment")
  expect_manual_output_match(res, "occ_code\\s+byte\\s+%8\\.0g\\s+Occupation")
  expect_manual_output_match(res, "msp\\s+byte\\s+%8\\.0g\\s+1 if married, spouse present")
  expect_manual_output_match(res, "nev_mar\\s+byte\\s+%8\\.0g\\s+1 if never married")
  expect_manual_output_match(res, "ln_wage\\s+float\\s+%9\\.0g\\s+ln\\(wage/GNP deflator\\)")
})

test_that("dlookfor: manual example 2 searches multiple strings and a quoted phrase", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "lookfor code married",
      "lookfor \"never married\""
    ),
    data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "idcode\\s+int\\s+%8\\.0g\\s+NLS ID")
  expect_manual_output_match(res, "msp\\s+byte\\s+%8\\.0g\\s+1 if married, spouse present")
  expect_manual_output_match(res, "nev_mar\\s+byte\\s+%8\\.0g\\s+1 if never married")
  expect_manual_output_match(res, "ind_code\\s+byte\\s+%8\\.0g\\s+Industry of employment")
  expect_manual_output_match(res, "occ_code\\s+byte\\s+%8\\.0g\\s+Occupation")
  # The phrase search should return only nev_mar, not every variable with
  # either word separately.
  expect_manual_output_match(res, "nev_mar\\s+byte\\s+%8\\.0g\\s+1 if never married")
})

test_that("dlookfor: R oracle confirms the variable names and labels", {
  d <- haven::read_dta(manual_data_path("nlswork"))
  labels <- vapply(d, function(x) attr(x, "label") %||% "", character(1))
  expect_true(all(c("idcode", "ind_code", "occ_code") %in% names(d)))
  expect_match(labels[["idcode"]], "NLS ID")
  expect_match(labels[["ind_code"]], "Industry of employment")
  expect_match(labels[["occ_code"]], "Occupation")
  expect_match(labels[["msp"]], "1 if married, spouse present")
  expect_match(labels[["nev_mar"]], "1 if never married")
  expect_match(labels[["ln_wage"]], "ln\\(wage/GNP deflator\\)")
  expect_equal(sum(grepl("code", names(d), ignore.case = TRUE) |
                     grepl("code", labels, ignore.case = TRUE)), 3L)
  expect_equal(sum(grepl("married", names(d), ignore.case = TRUE) |
                     grepl("married", labels, ignore.case = TRUE)), 2L)
})
