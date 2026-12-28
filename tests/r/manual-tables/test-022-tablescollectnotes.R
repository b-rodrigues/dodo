# Stata 19 Customizable Tables and Collected Results Reference Manual — collect notes
# https://www.stata.com/manuals/tablescollectnotes.pdf
#
# Manual example adds table notes after collecting:
#   . use https://www.stata-press.com/data/r19/nhanes2l
#   . replace agegrp = . if race==3 & agegrp==6
#   . quietly: collect _r_b: regress bpsystol agegrp#race
#   . collect style cell result[_r_b], nformat(%5.2f)
#   . collect layout (colname) (result)
#   . collect style showempty off
#   . collect notes "The reference category is white individuals in the 20- 29 age group."
#   . collect notes `"There were not any 70+ individuals in the "Other" category in our sample."'
#   . collect preview
# then stars/shownote, collect notes 0: "Source: NHANES II", collect query notes,
# remove note 2:, clear, and targeted fortags() notes.

test_that("collectnotes: manual example adds notes and previews the table", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "replace agegrp = . if race==3 & agegrp==6",
      "quietly: collect _r_b: regress bpsystol agegrp#race",
      "collect style cell result[_r_b], nformat(%5.2f)",
      "collect layout (colname) (result)",
      "collect style showempty off",
      'collect notes "The reference category is white individuals in the 20- 29 age group."',
      'collect notes `"There were not any 70+ individuals in the "Other" category in our sample."\'',
      "collect preview",
      'collect stars _r_p 0.01 "***" 0.05 "** " 0.1 "*  " 1 "   ", attach(_r_b) shownote',
      "collect preview",
      'collect notes 0: "Source: NHANES II"',
      "collect preview",
      "collect query notes",
      "collect notes 2:, clear",
      "collect query notes"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "20[-–]\\s*29 # White\\s+0\\.00")
  expect_manual_output_match(res, "20[-–]\\s*29 # Black\\s+-0\\.27")
  expect_manual_output_match(res, "20[-–]\\s*29 # Other\\s+-5\\.15")
  expect_manual_output_match(res, "Intercept\\s+117\\.51")
  expect_manual_output_match(res, "The reference category is")
  expect_manual_output_match(res, "white individuals in the")
  expect_manual_output_match(res, "There were not any 70\\+")
  expect_manual_output_match(res, "category in our sample\\.")
  expect_manual_output_match(res, "20[-–]\\s*29 # Other\\s+-5\\.15\\*")
  expect_manual_output_match(res, "30[-–]\\s*39 # White\\s+2\\.45\\*\\*\\*")
  expect_manual_output_match(res, "Intercept\\s+117\\.51\\*\\*\\*")
  expect_manual_output_match(res, "\\*\\*\\* p<\\.01, \\*\\* p<\\.05, \\* p<\\.1")
  expect_manual_output_match(res, "Source: NHANES II")
  expect_manual_output_match(res, "Note 2: There were not any 70\\+")
  # Source was inserted at the beginning of the notes (check the preview after note 0 was added).
  src_idx <- grep("Source: NHANES II", res$lines, perl = TRUE)
  res_after_src <- res
  res_after_src$lines <- if (length(src_idx) > 0L) res$lines[seq(src_idx[[1L]], length(res$lines))] else res$lines
  expect_manual_output_order(res_after_src, c("Source: NHANES II", "The reference category is",
                                              "There were not any 70\\+"))
})

test_that("collectnotes: collect query notes lists notes and removal renumbers them", {
  setup <- c(
    'use "nhanes2l.dta", clear',
    "collect clear",
    "quietly: collect _r_b: regress bpsystol bmi age",
    "collect layout (colname) (result)",
    'collect notes "Source: NHANES II"',
    'collect notes "Reference category note."',
    'collect notes "Empty cell note."'
  )

  res_all <- run_manual_example(c(setup, "collect query notes"), data = "nhanes2l")
  on.exit(unlink(res_all$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_all$status, 0L, info = res_all$output)
  expect_manual_output_match(res_all, "Note 1: Source: NHANES II")
  expect_manual_output_match(res_all, "Note 2: Reference category note\\.")
  expect_manual_output_match(res_all, "Note 3: Empty cell note\\.")

  res_removed <- run_manual_example(
    c(setup, "collect notes 2:, clear", "collect query notes"),
    data = "nhanes2l"
  )
  on.exit(unlink(res_removed$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_removed$status, 0L, info = res_removed$output)
  expect_manual_output_match(res_removed, "Note 1: Source: NHANES II")
  expect_manual_output_match(res_removed, "Note 2: Empty cell note\\.")
  expect_manual_output_no_match(res_removed, "Reference category note\\.")
})

test_that("collectnotes: collect notes, clear removes all notes", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "quietly: collect _r_b: regress bpsystol bmi age",
      "collect layout (colname) (result)",
      'collect notes "Temporary note."',
      "collect notes, clear",
      "collect query notes"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_no_match(res, "Temporary note\\.")
})

test_that("collectnotes: manual targeted-notes example with fortags()", {
  res <- run_manual_example(
    c(
      'use "nhanes2l.dta", clear',
      "collect clear",
      "replace agegrp = . if race==3 & agegrp==6",
      "quietly: collect _r_b: regress bpsystol agegrp#race",
      "collect style cell result[_r_b], nformat(%5.2f)",
      "collect layout (colname) (result)",
      "collect style showempty off",
      'collect notes "The reference category is white individuals in the 20- 29 age group."',
      'collect notes `"There were not any 70+ individuals in the "Other" category in our sample."\'',
      "collect preview",
      'collect stars _r_p 0.01 "***" 0.05 "** " 0.1 "*  " 1 "   ", attach(_r_b) shownote',
      "collect preview",
      'collect notes 0: "Source: NHANES II"',
      "collect preview",
      "collect query notes",
      "collect notes 2:, clear",
      "collect query notes",
      "collect get p_F = Ftail(e(df_m),e(df_r),e(F)), tags(cmdset[1])",
      "collect recode program_class nclass = eclass, fortags(program_class[nclass])",
      'collect stars _r_p p_F 0.01 "***" 0.05 "** " 0.1 "*  " 1 "   ", attach(_r_b F) shownote',
      "collect style cell result[F], nformat(%9.2f)",
      "collect style cell result[df_m df_r], nformat(%12.0fc)",
      "collect addtags group[1], fortags(result[df_m df_r F p_F])",
      "collect addtags group[2], fortags(result[_r_b _r_p])",
      "collect addtags colname[_hide], fortags(group[1])",
      "collect style header group, title(hide) level(hide)",
      "collect layout (colname) (result[_r_b df_m df_r F]) (group)",
      "collect notes 2:, clear",
      "collect notes `\"There were not any 70+ individuals in the \"Other\" category in our sample.\"', fortags(group[2])",
      'collect notes "Null hypothesis is all coefficients are zero.", fortags(group[1])',
      "collect preview",
      "collect query notes"
    ),
    data = "nhanes2l"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model DF\\s+Residual DF\\s+F statistic")
  expect_manual_output_match(res, "16\\s+10,323\\s+196\\.61\\*\\*\\*")
  expect_manual_output_match(res, "20[-–]\\s*29 # White\\s+0\\.00")
  expect_manual_output_match(res, "Intercept\\s+117\\.51\\*\\*\\*")
  expect_manual_output_match(res, "Source: NHANES II")
  expect_manual_output_match(res, "Null hypothesis is all")
  expect_manual_output_match(res, "coefficients are zero\\.")
  expect_manual_output_match(res, "There were not any 70\\+")
  expect_manual_output_match(res, "Common notes:")
  expect_manual_output_match(res, "Notes for tag: group\\[1\\]")
  expect_manual_output_match(res, "Notes for tag: group\\[2\\]")
})
