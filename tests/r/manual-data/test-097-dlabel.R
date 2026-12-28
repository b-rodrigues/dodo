# Stata 19 Data Management Reference Manual — label
# https://www.stata.com/manuals/dlabel.pdf
#
# Example 1: Creating a value label
#   use "hbp4.dta"
#   describe
#   label define yesno 0 "No" 1 "Yes"
#   label dir
#   label list yesno
#   label list
#
# Example 2: Modifying a value label
# Example 3: Dropping value labels
# Example 5: Renaming a value label
# Example 6: Saving value labels

test_that("dlabel: manual example 1 defines and lists yesno", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\"",
      "describe",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label dir",
      "label list yesno",
      "label list"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+1,130")
  expect_manual_output_match(res, "Variables:\\s+7")
  expect_manual_output_match(res, "female\\s+byte\\s+%8\\.0g\\s+sexlbl")
  expect_manual_output_match(res, "yesno")
  expect_manual_output_match(res, "sexlbl")
  expect_manual_output_match(res, "yesno:")
  expect_manual_output_match(res, "0\\s+No")
  expect_manual_output_match(res, "1\\s+Yes")
  expect_manual_output_match(res, "sexlbl:")
  expect_manual_output_match(res, "0\\s+Male")
  expect_manual_output_match(res, "1\\s+Female")
})

test_that("dlabel: manual example 2 rejects label define without add on an existing label", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label define yesno 2 maybe"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "label yesno already defined")
  expect_manual_output_match(res, "r\\(110\\)")
})

test_that("dlabel: manual example 2 add appends a new coding", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label define yesno 2 maybe, add",
      "label list yesno"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+No")
  expect_manual_output_match(res, "1\\s+Yes")
  expect_manual_output_match(res, "2\\s+maybe")
})

test_that("dlabel: manual example 2 add refuses to overwrite an existing coding", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label define yesno 2 maybe, add",
      "label define yesno 2 \"Don't know\", add"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "invalid attempt to modify label")
  expect_manual_output_match(res, "r\\(180\\)")
})

test_that("dlabel: manual example 2 modify changes and deletes an existing coding", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label define yesno 2 maybe, add",
      "label define yesno 2 \"Don't know\", modify",
      "label list yesno"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+No")
  expect_manual_output_match(res, "1\\s+Yes")
  expect_manual_output_match(res, "2\\s+Don't know")
  expect_manual_output_no_match(res, "2\\s+maybe")

  res2 <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label define yesno 2 maybe, add",
      "label define yesno 2 \"\", modify",
      "label list yesno"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "0\\s+No")
  expect_manual_output_match(res2, "1\\s+Yes")
  expect_manual_output_no_match(res2, "2\\s+(maybe|Don't know)")
})

test_that("dlabel: manual example 3 drops labels but keeps the variable association", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "label define yesno 0 \"No\" 1 \"Yes\"",
      "label drop yesno",
      "label dir",
      "label drop _all",
      "label dir",
      "describe female"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "female\\s+byte\\s+%8\\.0g\\s+sexlbl")
  expect_manual_output_no_match(res, "^yesno$")
})

test_that("dlabel: manual example 5 renames sexlbl to sex and updates female", {
  res <- run_manual_example(
    c(
      "use \"hbp4.dta\", clear",
      "describe female",
      "label list sexlbl",
      "label rename sexlbl sex",
      "label dir",
      "label list sex",
      "describe female"
    ),
    data = c("hbp4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "female\\s+byte\\s+%8\\.0g\\s+sexlbl")
  expect_manual_output_match(res, "sexlbl:")
  expect_manual_output_match(res, "0\\s+Male")
  expect_manual_output_match(res, "1\\s+Female")
  expect_manual_output_match(res, "female\\s+byte\\s+%8\\.0g\\s+sex\\b")
})

test_that("dlabel: manual example 6 saves value labels to a do-file", {
  res <- run_manual_example(
    c(
      "clear",
      "label define yesnomaybe 1 \"Yes\" 2 \"No\" 3 \"Maybe\"",
      "label save yesnomaybe using ynfile",
      "type ynfile.do",
      "clear",
      "label dir",
      "run ynfile",
      "label dir"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "file ynfile\\.do saved")
  expect_manual_output_match(res, "label define yesnomaybe 1 .*Yes.*modify")
  expect_manual_output_match(res, "label define yesnomaybe 2 .*No.*modify")
  expect_manual_output_match(res, "label define yesnomaybe 3 .*Maybe.*modify")
  expect_manual_output_match(res, "yesnomaybe")
})

test_that("dlabel: R oracle confirms hbp4 has the sexlbl value label", {
  raw <- haven::read_dta(manual_data_path("hbp4"))
  expect_equal(nrow(raw), 1130L)
  expect_equal(names(raw), c("id", "city", "year", "age_grp", "race", "hbp", "female"))
  lbl <- attr(raw$female, "labels")
  expect_equal(unname(lbl), c(0, 1))
  expect_equal(names(lbl), c("Male", "Female"))
  expect_null(attr(raw$female, "label", exact = TRUE))
})
