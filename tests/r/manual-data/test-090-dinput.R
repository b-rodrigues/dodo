# Stata 19 Data Management Reference Manual — input
# https://www.stata.com/manuals/dinput.pdf
#
# Example 1:
#   input                    // nothing to input; r(104)
#   input acc_rate spdlimit
#          4.58 55
#          2.86 60
#          1.61 .
#          end
# Example 2: input (adds the fourth observation 3.02 60)
# Example 3: input acc_pts / input junk (adds variables)
# Example 4: input str16 name age str6 sex (strings)
# Example 5: input str16 name byte age str6 sex (numeric storage types)
# Technical notes: , label and , automatic with sexlbl

test_that("dinput: manual example 1 reports nothing to input with no varlist", {
  res <- run_manual_example(c("input"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "nothing to input")
  expect_manual_output_match(res, "r\\(104\\)")
})

test_that("dinput: manual examples 1-3 add observations and variables", {
  res <- run_manual_example(c(
    "input acc_rate spdlimit",
    "4.58 55",
    "2.86 60",
    "1.61 .",
    "end",
    "list",
    "input",
    "3.02 60",
    "end",
    "list",
    "input acc_pts",
    "4.6",
    "4.4",
    "2.2",
    "4.7",
    "input junk",
    "1",
    "2",
    "end",
    "list"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "acc_rate\\s+spdlimit")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55")
  expect_manual_output_match(res, "2\\.\\s+2\\.86\\s+60")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.")
  expect_manual_output_match(res, "4\\.\\s+3\\.02\\s+60")
  expect_manual_output_match(res, "1\\.\\s+4\\.58\\s+55\\s+4\\.6\\s+1")
  expect_manual_output_match(res, "2\\.\\s+2\\.86\\s+60\\s+4\\.4\\s+2")
  expect_manual_output_match(res, "3\\.\\s+1\\.61\\s+\\.\\s+2\\.2\\s+\\.")
  expect_manual_output_match(res, "4\\.\\s+3\\.02\\s+60\\s+4\\.7\\s+\\.")
})

test_that("dinput: manual example 4 inputs string variables", {
  res <- run_manual_example(c(
    "input str16 name age str6 sex",
    "\"Arthur Doyle\" 22 male",
    "\"Mary Hope\" 37 \"female\"",
    "\"Guy Fawkes\" 48 male",
    "\"Kriste Yeager\" 25 female",
    "end",
    "describe",
    "list"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "name\\s+str16")
  expect_manual_output_match(res, "age\\s+float")
  expect_manual_output_match(res, "sex\\s+str6")
  expect_manual_output_match(res, "1\\.\\s+Arthur Doyle\\s+22\\s+male")
  expect_manual_output_match(res, "2\\.\\s+Mary Hope\\s+37\\s+female")
  expect_manual_output_match(res, "3\\.\\s+Guy Fawkes\\s+48\\s+male")
  expect_manual_output_match(res, "4\\.\\s+Kriste Yeager\\s+25\\s+female")
})

test_that("dinput: manual example 5 specifies numeric storage types", {
  res <- run_manual_example(c(
    "input str16 name byte age str6 sex",
    "\"Arthur Doyle\" 22 male",
    "\"Mary Hope\" 37 \"female\"",
    "\"Guy Fawkes\" 48 male",
    "\"Kriste Yeager\" 25 female",
    "end",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "name\\s+str16")
  expect_manual_output_match(res, "age\\s+byte")
  expect_manual_output_match(res, "sex\\s+str6")
})

test_that("dinput: technical note uses label option to map strings to codes", {
  res <- run_manual_example(c(
    "label define sexlbl 0 \"Male\" 1 \"Female\"",
    "input str16 name byte(age sex:sexlbl), label",
    "\"Arthur Doyle\" 22 male",
    "\"Mary Hope\" 37 \"female\"",
    "\"Guy Fawkes\" 48 male",
    "\"Kriste Yeager\" 25 female",
    "end",
    "list",
    "tabulate sex",
    "input, label",
    "\"Mark Esman\" 26 male",
    "end",
    "list in 5/5"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+Arthur Doyle\\s+22\\s+[Mm]ale")
  expect_manual_output_match(res, "[Mm]ale\\s+2\\s+50\\.00\\s+50\\.00")
  expect_manual_output_match(res, "[Ff]emale\\s+2\\s+50\\.00\\s+100\\.00")
  expect_manual_output_match(res, "Total\\s+4\\s+100\\.00")
  expect_manual_output_match(res, "5\\.\\s+Mark Esman\\s+26\\s+[Mm]ale")
})

test_that("dinput: technical note automatic creates value labels on input", {
  res <- run_manual_example(c(
    "drop _all",
    "label drop _all",
    "input str16 name byte(age sex:sexlbl), automatic",
    "\"Arthur Doyle\" 22 male",
    "\"Mary Hope\" 37 \"female\"",
    "\"Guy Fawkes\" 48 male",
    "\"Kriste Yeager\" 25 female",
    "end",
    "label list sexlbl"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "sexlbl:")
  expect_manual_output_match(res, "1\\s+Male")
  expect_manual_output_match(res, "2\\s+Female")
})
