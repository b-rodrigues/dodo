# Stata 19 Data Management Reference Manual — frame putlabel
# https://www.stata.com/manuals/dframeputlabel.pdf
#
# Example 1 assumes several frames exist and only the current frame has value
# labels. Setup defines the manual's value labels and frames, then runs:
#   label list
#   frames dir
#   frame putlabel agecat, into(f1)
#   frame f1: label list
#   label copy agecat agecat, toframe(f1)
#   frame putlabel _all, into(f2 f3 f4 f5)
#   frame f5: label dir

putlabel_setup <- c(
  "label define leaning 1 Liberal 2 Moderate 3 Conservative",
  "label define agecat 0 \"1-5\" 2 \"6-12\" 3 \"13-19\" 4 \"20-29\" 5 \"30-39\" 6 \"40-49\" 7 \"50+\"",
  "label define logic 0 False 1 True",
  "label define sex 0 Male 1 Female",
  "label define onoff 0 Off 1 On",
  "frame create f1",
  "frame create f2",
  "frame create f3",
  "frame create f4",
  "frame create f5"
)

test_that("dframeputlabel: manual example 1 copies agecat to f1", {
  res <- run_manual_example(c(
    putlabel_setup,
    "label list",
    "frames dir",
    "frame putlabel agecat, into(f1)",
    "frame f1: label list"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "leaning:")
  expect_manual_output_match(res, "1\\s+Liberal")
  expect_manual_output_match(res, "agecat:")
  expect_manual_output_match(res, "0\\s+1-5")
  expect_manual_output_match(res, "7\\s+50\\+")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?f1\\s")
  expect_manual_output_match(res, "^\\s*(\\*\\s*)?f5\\s")
})

test_that("dframeputlabel: manual example 1 copy to all frames and dir in f5", {
  res <- run_manual_example(c(
    putlabel_setup,
    "frame putlabel _all, into(f2 f3 f4 f5)",
    "frame f5: label dir"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*onoff\\s*$")
  expect_manual_output_match(res, "^\\s*sex\\s*$")
  expect_manual_output_match(res, "^\\s*logic\\s*$")
  expect_manual_output_match(res, "^\\s*agecat\\s*$")
  expect_manual_output_match(res, "^\\s*leaning\\s*$")
})

test_that("dframeputlabel: label copy is equivalent to frame putlabel", {
  res <- run_manual_example(c(
    putlabel_setup,
    "label copy agecat agecat, toframe(f1)",
    "frame f1: label list agecat"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+1-5")
  expect_manual_output_match(res, "7\\s+50\\+")
})
