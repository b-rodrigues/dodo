# Stata 19 Base Reference Manual — update
# https://www.stata.com/manuals/rupdate.pdf
#
# Manual says update without a subcommand reports the local update level and
# stores its results in r(); this avoids contacting the update servers:
#   update

test_that("update: local update report and stored results", {
  res <- run_manual_example(
    c(
      "update",
      'display "UPDATE_NAME=" r(name_exe)',
      'display "UPDATE_EXE=" r(inst_exe)',
      'display "UPDATE_ADO=" r(inst_ado)',
      'display "UPDATE_DIR_EXE=" r(dir_exe)',
      'display "UPDATE_AVBL_EXE=" r(avbl_exe)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_true(nzchar(manual_tag(res, "UPDATE_NAME")))
  expect_false(identical(manual_tag(res, "UPDATE_NAME"), "."))
  expect_gt(manual_num(res, "UPDATE_EXE"), 0)
  expect_gt(manual_num(res, "UPDATE_ADO"), 0)
  expect_true(nzchar(manual_tag(res, "UPDATE_DIR_EXE")))
  expect_identical(manual_tag(res, "UPDATE_AVBL_EXE"), ".")
  expect_manual_output_match(res, "Stata executable")
  expect_manual_output_match(res, "ado-files|Ado-file updates")
})
