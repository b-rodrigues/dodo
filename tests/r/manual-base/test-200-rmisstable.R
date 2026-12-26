# Stata 19 Base Reference Manual — misstable
# https://www.stata.com/manuals/rmisstable.pdf
#
# Covers every runnable offline example and documented option in the manual:
#   Intro (p. 5):
#     use "studentsurvey.dta", clear
#     summarize
#   Example 1 — misstable summarize (p. 6):
#     misstable summarize
#     quietly misstable summarize, generate(miss_)
#     describe miss_*
#   Options for misstable summarize (pp. 1, 3–4, 10):
#     all, showzeros, generate(stub, exok), if qualifier, no-missing r(vartype)="none",
#     r(K_uniq) = . when >500 unique nonmissing values
#   Example 2 — misstable patterns (pp. 7–8):
#     misstable patterns
#     misstable patterns, frequency
#     misstable patterns, bypatterns
#     misstable patterns comment age female offcampus dept
#     misstable patterns dept female age
#     misstable patterns dept female age, asis
#     misstable patterns, replace clear
#     list
#   Example 3 — misstable tree (p. 8):
#     use "studentsurvey.dta", clear
#     misstable tree, frequency
#     misstable tree
#     misstable tree age female dept, asis
#   Example 4 — misstable nested (p. 9):
#     misstable nested
#     misstable nested, exok

test_that("misstable: Example 1 — intro summarize and misstable summarize (pp. 5–6)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "summarize",
      "misstable summarize",
      'display "R_NEQ=" r(N_eq_dot)',
      'display "R_NGT=" r(N_gt_dot)',
      'display "R_NLT=" r(N_lt_dot)',
      'display "R_KUNIQ=" r(K_uniq)',
      'display "R_MIN=" r(min)',
      'display "R_MAX=" r(max)',
      'display "R_VARTYPE=" r(vartype)'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Intro summarize output (p. 5)
  expect_manual_row_approx(res, "^\\s*m1\\s+", c(125, 2.456, 0.8376619, 1, 4), tol = 1e-6, label = "sum m1")
  expect_manual_row_approx(res, "^\\s*m2\\s+", c(125, 2.472, 0.8089818, 1, 4), tol = 1e-6, label = "sum m2")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(122, 18.97541, 0.8763477, 17, 21), tol = 1e-5, label = "sum age")
  expect_manual_row_approx(res, "^\\s*female\\s+", c(122, 0.5245902, 0.5014543, 0, 1), tol = 1e-6, label = "sum female")
  expect_manual_row_approx(res, "^\\s*dept\\s+", c(116, 2.491379, 1.226488, 1, 4), tol = 1e-6, label = "sum dept")
  expect_manual_row_approx(res, "^\\s*offcampus\\s+", c(125, 0.36, 0.4819316, 0, 1), tol = 1e-6, label = "sum offcampus")
  expect_manual_output_match(res, "^\\s*comment\\s+0\\s*$")

  # misstable summarize header and rows (p. 6)
  expect_manual_output_match(res, "Obs<\\.")
  expect_manual_output_match(res, "Unique")
  expect_manual_output_match(res, "Variable\\s*\\|?\\s+Obs=\\.\\s+Obs>\\.\\s+Obs<\\.\\s*\\|?\\s+values\\s+Min\\s+Max")
  expect_manual_output_match(res, "^\\s*age\\s+3\\s+122\\s+5\\s+17\\s+21\\s*$")
  expect_manual_output_match(res, "^\\s*female\\s+3\\s+122\\s+2\\s+0\\s+1\\s*$")
  expect_manual_output_match(res, "^\\s*dept\\s+9\\s+116\\s+4\\s+1\\s+4\\s*$")

  # Manual p. 6: string variable `comment` and complete numeric vars must be omitted by default
  misstable_start <- grep("Obs=\\.", res$lines)
  if (length(misstable_start) > 0L) {
    tbl_lines <- res$lines[seq(misstable_start[[1]], length(res$lines))]
    expect_false(
      any(grepl("^\\s*comment\\s+\\d+", tbl_lines, perl = TRUE)),
      info = paste("String variable `comment` must be omitted from misstable summarize\n", res$output)
    )
    expect_false(
      any(grepl("^\\s*(m1|m2|offcampus)\\s+\\d+", tbl_lines, perl = TRUE)),
      info = paste("Complete numeric vars must be omitted without `all`\n", res$output)
    )
  }

  # Stored r() results for last variable summarized (dept) (p. 10)
  expect_equal(manual_num(res, "R_NEQ"), 9, tolerance = 0)
  expect_equal(manual_num(res, "R_NGT"), 0, tolerance = 0)
  expect_equal(manual_num(res, "R_NLT"), 116, tolerance = 0)
  expect_equal(manual_num(res, "R_KUNIQ"), 4, tolerance = 0)
  expect_equal(manual_num(res, "R_MIN"), 1, tolerance = 0)
  expect_equal(manual_num(res, "R_MAX"), 4, tolerance = 0)
  expect_identical(manual_tag(res, "R_VARTYPE"), "numeric")
})

test_that("misstable: Example 1 — generate(miss_) creates indicators for incomplete numeric vars only (p. 6)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "quietly misstable summarize, generate(miss_)",
      "describe miss_*",
      "summarize miss_age miss_female miss_dept"
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "miss_age\\s+byte\\s+%8\\.0g\\s+\\(age>=\\.\\)")
  expect_manual_output_match(res, "miss_female\\s+byte\\s+%8\\.0g\\s+\\(female>=\\.\\)")
  expect_manual_output_match(res, "miss_dept\\s+byte\\s+%8\\.0g\\s+\\(dept>=\\.\\)")
  # Manual p. 6: only 3 indicator variables created (no miss_comment for string var)
  expect_false(
    any(grepl("\\bmiss_comment\\b", res$lines)),
    info = paste("`miss_comment` must not be generated for string variable `comment`\n", res$output)
  )
  expect_manual_row_approx(res, "^\\s*miss_age\\s+", c(125, 0.024, 0.1536649, 0, 1), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*miss_female\\s+", c(125, 0.024, 0.1536649, 0, 1), tol = 1e-6)
  expect_manual_row_approx(res, "^\\s*miss_dept\\s+", c(125, 0.072, 0.2595281, 0, 1), tol = 1e-6)
})

test_that("misstable summarize: all and showzeros options (pp. 1, 3–4)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable summarize m1 m2 age female dept offcampus, all showzeros",
      'display "R_NEQ=" r(N_eq_dot)',
      'display "R_NGT=" r(N_gt_dot)',
      'display "R_NLT=" r(N_lt_dot)',
      'display "R_KUNIQ=" r(K_uniq)',
      'display "R_MIN=" r(min)',
      'display "R_MAX=" r(max)',
      'display "R_VARTYPE=" r(vartype)'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # showzeros prints 0 in Obs=. and Obs>. columns; all includes m1, m2, offcampus
  expect_manual_output_match(res, "^\\s*m1\\s+0\\s+0\\s+125\\s+4\\s+1\\s+4\\s*$")
  expect_manual_output_match(res, "^\\s*m2\\s+0\\s+0\\s+125\\s+4\\s+1\\s+4\\s*$")
  expect_manual_output_match(res, "^\\s*age\\s+3\\s+0\\s+122\\s+5\\s+17\\s+21\\s*$")
  expect_manual_output_match(res, "^\\s*female\\s+3\\s+0\\s+122\\s+2\\s+0\\s+1\\s*$")
  expect_manual_output_match(res, "^\\s*dept\\s+9\\s+0\\s+116\\s+4\\s+1\\s+4\\s*$")
  expect_manual_output_match(res, "^\\s*offcampus\\s+0\\s+0\\s+125\\s+2\\s+0\\s+1\\s*$")

  # Stored results for last variable (offcampus)
  expect_equal(manual_num(res, "R_NEQ"), 0, tolerance = 0)
  expect_equal(manual_num(res, "R_NGT"), 0, tolerance = 0)
  expect_equal(manual_num(res, "R_NLT"), 125, tolerance = 0)
  expect_equal(manual_num(res, "R_KUNIQ"), 2, tolerance = 0)
  expect_equal(manual_num(res, "R_MIN"), 0, tolerance = 0)
  expect_equal(manual_num(res, "R_MAX"), 1, tolerance = 0)
  expect_identical(manual_tag(res, "R_VARTYPE"), "numeric")
})

test_that("misstable summarize: if qualifier, no-missing r(vartype)=none, and generate(stub, exok)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable summarize age female dept if offcampus == 1",
      'display "IF_NLT=" r(N_lt_dot)',
      "misstable summarize m1",
      'display "NONE_TYPE=" r(vartype)',
      'display "NONE_NEQ=" r(N_eq_dot)',
      "clear",
      "set obs 4",
      "gen x = 1 in 1",
      "replace x = . in 2",
      "replace x = .a in 3",
      "replace x = 2 in 4",
      "misstable summarize x",
      'display "EX_EQ=" r(N_eq_dot)',
      'display "EX_GT=" r(N_gt_dot)',
      'display "EX_LT=" r(N_lt_dot)',
      "misstable summarize x, generate(mx_, exok)",
      "describe mx_x",
      'display "MX_O2=" mx_x[2]',
      'display "MX_O3=" mx_x[3]'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*age\\s+1\\s+44\\s+5\\s+17\\s+21\\s*$")
  expect_manual_output_match(res, "^\\s*female\\s+1\\s+44\\s+2\\s+0\\s+1\\s*$")
  expect_manual_output_match(res, "^\\s*dept\\s+4\\s+41\\s+4\\s+1\\s+4\\s*$")
  expect_equal(manual_num(res, "IF_NLT"), 41, tolerance = 0)

  # Manual p. 10: r(vartype)="none" and scalars set to . when no variables are summarized
  expect_identical(manual_tag(res, "NONE_TYPE"), "none")
  expect_identical(manual_tag(res, "NONE_NEQ"), ".")

  # Extended missing values: Obs=. is 1, Obs>. is 1, Obs<. is 2
  expect_manual_output_match(res, "^\\s*x\\s+1\\s+1\\s+2\\s+2\\s+1\\s+2\\s*$")
  expect_equal(manual_num(res, "EX_EQ"), 1, tolerance = 0)
  expect_equal(manual_num(res, "EX_GT"), 1, tolerance = 0)
  expect_equal(manual_num(res, "EX_LT"), 2, tolerance = 0)
  # generate(mx_, exok) must create `mx_x` (NOT `mx_, exokx`) with .a treated as complete (0)
  expect_manual_output_match(res, "mx_x\\s+byte\\s+%8\\.0g")
  expect_equal(manual_num(res, "MX_O2"), 1, tolerance = 0)
  expect_equal(manual_num(res, "MX_O3"), 0, tolerance = 0)
})

test_that("misstable summarize: r(K_uniq) is missing when unique nonmissing > 500 (p. 10)", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 502",
      "gen x = _n",
      "replace x = . in 1",
      "misstable summarize x",
      'display "R_KUNIQ=" r(K_uniq)',
      'display "R_NLT=" r(N_lt_dot)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_identical(manual_tag(res, "R_KUNIQ"), ".")
  expect_equal(manual_num(res, "R_NLT"), 501, tolerance = 0)
})

test_that("misstable: Example 2 — misstable patterns and stored results (p. 7, 10)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable patterns",
      'display "R_NCOMP=" r(N_complete)',
      'display "R_NINCOMP=" r(N_incomplete)',
      'display "R_K=" r(K)',
      'display "R_VARS=" r(vars)'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Missing-value patterns")
  expect_manual_output_match(res, "\\(1 means complete\\)")
  expect_manual_output_match(res, "Percent\\s+1\\s+2\\s+3")
  expect_manual_output_match(res, "^\\s*93%\\s+1\\s+1\\s+1\\s*$")
  expect_manual_output_match(res, "^\\s*5\\s+1\\s+1\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*2\\s+0\\s+0\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*100%\\s*$")
  expect_manual_output_match(res, "Variables are\\s+\\(1\\)\\s+age\\s+\\(2\\)\\s+female\\s+\\(3\\)\\s+dept")

  # Stored results (p. 10)
  expect_equal(manual_num(res, "R_NCOMP"), 116, tolerance = 0)
  expect_equal(manual_num(res, "R_NINCOMP"), 9, tolerance = 0)
  expect_equal(manual_num(res, "R_K"), 3, tolerance = 0)
  expect_identical(manual_tag(res, "R_VARS"), "age female dept")
})

test_that("misstable patterns: frequency, bypatterns, varlist reordering, and asis (pp. 1, 7)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable patterns, frequency",
      "misstable patterns, bypatterns",
      "misstable patterns comment age female offcampus dept",
      "misstable patterns dept female age",
      "misstable patterns dept female age, asis",
      'display "ASIS_VARS=" r(vars)'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # frequency mode reports exact counts: 116, 6, 3
  expect_manual_output_match(res, "^\\s*116\\s+1\\s+1\\s+1\\s*$")
  expect_manual_output_match(res, "^\\s*6\\s+1\\s+1\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*3\\s+0\\s+0\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*125\\s*$")
  # asis preserves given order: dept female age
  expect_identical(manual_tag(res, "ASIS_VARS"), "dept female age")
  expect_manual_output_match(res, "Variables are\\s+\\(1\\)\\s+dept\\s+\\(2\\)\\s+female\\s+\\(3\\)\\s+age")
})

test_that("misstable patterns: replace clear dataset output (pp. 7–8)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable patterns, replace clear",
      "list"
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(summary data now in memory\\)")
  expect_manual_output_match(res, "_freq\\s+age\\s+female\\s+dept")
  expect_manual_output_match(res, "1\\.\\s+3\\s+0\\s+Male\\s+0")
  expect_manual_output_match(res, "2\\.\\s+6\\s+1\\s+Female\\s+0")
  expect_manual_output_match(res, "3\\.\\s+116\\s+1\\s+Female\\s+1")
})

test_that("misstable: Example 3 — misstable tree, frequency and stored r(vars) (pp. 8, 10)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable tree, frequency",
      'display "R_VARS=" r(vars)',
      "misstable tree",
      "misstable tree age female dept, asis",
      'display "ASIS_VARS=" r(vars)'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Nested pattern of missing values")
  expect_manual_output_match(res, "dept\\s+age\\s+female")
  expect_manual_output_match(res, "^\\s*9\\s+3\\s+3\\s*$")
  expect_manual_output_match(res, "^\\s*6\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*116\\s+0\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*116\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*116\\s*$")
  expect_manual_output_match(res, "\\(number missing listed first\\)")
  expect_identical(manual_tag(res, "R_VARS"), "dept age female")
  expect_identical(manual_tag(res, "ASIS_VARS"), "age female dept")
})

test_that("misstable: Example 4 — misstable nested and stored results (pp. 9, 11)", {
  res <- run_manual_example(
    c(
      'use "studentsurvey.dta", clear',
      "misstable nested",
      'display "R_K=" r(K)',
      'display "R_STMT1=" r(stmt1)',
      'display "R_STMT1WC=" r(stmt1wc)',
      'display "R_VARS=" r(vars)'
    ),
    data = "studentsurvey"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+female\\(3\\)\\s+<->\\s+age\\(3\\)\\s+->\\s+dept\\(9\\)")
  expect_equal(manual_num(res, "R_K"), 1, tolerance = 0)
  expect_identical(manual_tag(res, "R_STMT1"), "female <-> age -> dept")
  expect_identical(manual_tag(res, "R_STMT1WC"), "female(3) <-> age(3) -> dept(9)")
  expect_true(all(c("age", "female", "dept") %in% strsplit(manual_tag(res, "R_VARS"), "\\s+")[[1]]))
})

test_that("misstable nested: exok treats extended missing values as nonmissing (pp. 2–3)", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 5",
      "gen a = _n",
      "gen b = _n",
      "replace a = . in 1",
      "replace b = . in 1",
      "replace b = .a in 2",
      "misstable nested, exok",
      'display "R_K=" r(K)',
      'display "R_STMT1WC=" r(stmt1wc)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "R_K"), 1, tolerance = 0)
  expect_manual_output_match(res, "<->")
  expect_manual_output_match(res, "\\(1\\)")
})
