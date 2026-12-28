# Stata 19 Data Management Reference Manual — outfile
# https://www.stata.com/manuals/doutfile.pdf
#
# Example 1: Basic usage (seven employees; name, empno, salary, sex)
#   list
#   outfile using employee
#   type employee.raw
#
# Example 2: Overwriting an existing file
#   outfile using employee       (file employee.raw already exists, r(602))
#   outfile using employee, replace
#
# Example 3: Creating data dictionaries
#   outfile using employee, dict replace
#   type employee.dct
#
# Example 4: Working with dates
#   use "outfilexmpl.dta", clear
#   outfile using sp
#   type sp.raw

employee_setup <- c(
  "clear",
  "input str15 name float empno float salary byte sex",
  "\"Carl Marks\" 57213 24000 0",
  "\"Irene Adler\" 47229 27000 1",
  "\"Adam Smith\" 57323 24000 0",
  "\"David Wallis\" 57401 24500 0",
  "\"Mary Rogers\" 57802 27000 1",
  "\"Carolyn Frank\" 57805 24000 1",
  "\"Robert Lawson\" 57824 22500 0",
  "end",
  "label define sexlbl 0 \"male\" 1 \"female\"",
  "label values sex sexlbl",
  "label variable name \"Employee name\"",
  "label variable empno \"Employee number\"",
  "label variable salary \"Annual salary\"",
  "label variable sex \"Sex\""
)

test_that("doutfile: manual example 1 writes the employee raw file", {
  res <- run_manual_example(c(
    employee_setup,
    "list",
    "outfile using employee",
    "type employee.raw"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Carl Marks\\s+57213\\s+24,?000\\s+male")
  expect_manual_output_match(res, "\"Carl Marks\"\\s+57213\\s+24000\\s+\"male\"")
  expect_manual_output_match(res, "\"Irene Adler\"\\s+47229\\s+27000\\s+\"female\"")
  expect_manual_output_match(res, "\"Adam Smith\"\\s+57323\\s+24000\\s+\"male\"")
  expect_manual_output_match(res, "\"David Wallis\"\\s+57401\\s+24500\\s+\"male\"")
  expect_manual_output_match(res, "\"Mary Rogers\"\\s+57802\\s+27000\\s+\"female\"")
  expect_manual_output_match(res, "\"Carolyn Frank\"\\s+57805\\s+24000\\s+\"female\"")
  expect_manual_output_match(res, "\"Robert Lawson\"\\s+57824\\s+22500\\s+\"male\"")
})

test_that("doutfile: manual technical notes write nolabel, noquote, and comma files", {
  res <- run_manual_example(c(
    employee_setup,
    "outfile using employ2, nolabel",
    "type employ2.raw",
    "outfile using employ3, noquote",
    "type employ3.raw",
    "outfile using employee, comma",
    "type employee.raw"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\"Carl Marks\"\\s+57213\\s+24000\\s+0\\s*$")
  expect_manual_output_match(res, "Carl Marks\\s+57213\\s+24000\\s+male")
  expect_manual_output_match(res, "\"Carl Marks\",57213,24000,\"male\"")
  expect_manual_output_match(res, "\"Irene Adler\",47229,27000,\"female\"")
  expect_manual_output_match(res, "\"Robert Lawson\",57824,22500,\"male\"")
})

test_that("doutfile: manual example 2 refuses overwrite then allows replace", {
  res <- run_manual_example(c(
    employee_setup,
    "outfile using employee",
    "outfile using employee"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "file employee\\.raw already exists")
  expect_manual_output_match(res, "r\\(602\\)")

  res2 <- run_manual_example(c(
    employee_setup,
    "outfile using employee",
    "outfile using employee, replace",
    "type employee.raw"
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "\"Robert Lawson\"\\s+57824\\s+22500\\s+\"male\"")
})

test_that("doutfile: manual example 3 writes a data dictionary", {
  res <- run_manual_example(c(
    employee_setup,
    "outfile using employee, dict replace",
    "type employee.dct"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "dictionary \\{")
  expect_manual_output_match(res, "str15\\s+name\\s+.*Employee name")
  expect_manual_output_match(res, "float\\s+empno\\s+.*Employee number")
  expect_manual_output_match(res, "float\\s+salary\\s+.*Annual salary")
  expect_manual_output_match(res, "(float|byte)\\s+sex\\s+:sexlbl\\s+.*Sex")
  expect_manual_output_match(res, "\"Carl Marks\"\\s+57213\\s+24000\\s+\"male\"")
})

test_that("doutfile: manual example 4 preserves date display in sp.raw", {
  res <- run_manual_example(
    c(
      "use \"outfilexmpl.dta\", clear",
      "describe",
      "list",
      "outfile using sp",
      "type sp.raw"
    ),
    data = c("outfilexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "date\\s+int\\s+%td\\s+Date")
  expect_manual_output_match(res, "1\\.\\s+02jan2001\\s+1320\\.28\\s+1320\\.28\\s+1276\\.05\\s+1283\\.27\\s+11,294")
  expect_manual_output_match(res, "\"02jan2001\"\\s+1320\\.28\\s+1320\\.28\\s+1276\\.05\\s+1283\\.27\\s+11294")
  expect_manual_output_match(res, "\"31jan2001\"\\s+1373\\.73\\s+1383\\.37\\s+1364\\.66\\s+1366\\.01\\s+12953")
})

test_that("doutfile: R oracle confirms the employee values", {
  res <- run_manual_example(c(employee_setup, "save employee, replace"))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  d <- haven::read_dta(file.path(res$workdir, "employee.dta"))
  expect_equal(as.character(d$name), c(
    "Carl Marks", "Irene Adler", "Adam Smith", "David Wallis",
    "Mary Rogers", "Carolyn Frank", "Robert Lawson"
  ))
  expect_equal(as.numeric(d$empno), c(57213, 47229, 57323, 57401, 57802, 57805, 57824))
  expect_equal(as.numeric(d$salary), c(24000, 27000, 24000, 24500, 27000, 24000, 22500))
  expect_equal(as.integer(d$sex), c(0, 1, 0, 0, 1, 1, 0))
})
