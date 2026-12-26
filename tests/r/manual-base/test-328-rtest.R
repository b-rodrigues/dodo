# Stata 19 Base Reference Manual — test
# https://www.stata.com/manuals/rtest.pdf
#
# Introductory examples (census3):
#   Example 1:  test 3.region=0
#   Example 2:  test 2.region=21
#   Example 3:  display Ftail(...); test 2.region=4.region
#   Example 4:  test 2*(2.region-3*(3.region-4.region))=3.region+2.region+6*(4.region-3.region)
#   Tech note:  test 2.region/3.region=2.region+3.region (r(131))
#   Example 5:  test (2.region=0) (3.region=0) (4.region=0); test 2.region=3.region=4.region=0
#   Tech note:  accumulate & notest
#   Example 6:  test 2.region 3.region 4.region
#   Example 7:  test i(2/4).region (r(111)); testparm i(2/4).region; testparm i.region
#               census4: test reg2-reg4 (r(111)); testparm reg2-reg4;
#                        test region reg1 reg2 reg3 reg4 (r(111)); testparm reg*
#   Example 8:  test (replay)
#   Example 9:  test 2.region=3.region=4.region; test (2.region=3.region) (2.region=4.region);
#               test (2.region=3.region) (2.region=4.region) (3.region=4.region) (Constraint 3 dropped)
#   Example 10: testparm i(2/4).region, equal; test 2.region=3.region, notest / accum
#   Tech note:  test (2.region=4.region) (2.region=20) (4.region=21) (Constraint 2 dropped)
#
# Special syntaxes after multiple-equation estimation (auto, sureg):
#   sureg (price foreign mpg displ) (weight foreign length)
#   test [price]foreign; test [price]foreign [weight]foreign; test foreign; test length
#   test mpg=displ; test [price]mpg = [price]displ; test [price]foreign = [weight]foreign
#   test [price]; test [price]: foreign displ; test ([price]: foreign) ([weight]: foreign)
#   test [price=weight] (r(111)); test [price=weight], common; test [price=weight], common cons
#   test [price=weight]: foreign
#   test [price=weight], common coef
#   test [price=weight], common cons mtest
#   test [price=weight], common cons mtest(b)

slice_section <- function(res, tag) {
  start_marker <- paste0("===START:", tag, "===")
  end_marker <- paste0("===END:", tag, "===")
  s <- which(trimws(res$lines) == start_marker)
  e <- which(trimws(res$lines) == end_marker)
  if (length(s) == 0L || length(e) == 0L || e[[1]] <= s[[1]]) {
    return(list(lines = character(), output = paste0("(missing section ", tag, ")\n", res$output)))
  }
  lines <- if (e[[1]] - s[[1]] > 1L) res$lines[(s[[1]] + 1L):(e[[1]] - 1L)] else character()
  list(lines = lines, output = paste(lines, collapse = "\n"))
}

expect_section_match <- function(res, tag, pattern) {
  sec <- slice_section(res, tag)
  expect_true(
    any(grepl(pattern, sec$lines, perl = TRUE)),
    info = paste(
      "Section", tag, "did not match manual pattern:", pattern,
      "\n--- Section output ---\n", sec$output
    )
  )
}

expect_section_no_match <- function(res, tag, pattern) {
  sec <- slice_section(res, tag)
  expect_false(
    any(grepl(pattern, sec$lines, perl = TRUE)),
    info = paste(
      "Section", tag, "unexpectedly matched pattern:", pattern,
      "\n--- Section output ---\n", sec$output
    )
  )
}

expect_section_rc <- function(res, tag, expected_rc) {
  got <- manual_num(res, paste0("RC_", tag))
  expect_identical(
    got, as.numeric(expected_rc),
    info = paste0("Section ", tag, " _rc mismatch\n", slice_section(res, tag)$output)
  )
}

wrap_sec <- function(tag, cmds) {
  c(
    sprintf('display "===START:%s==="', tag),
    cmds,
    sprintf('display "===END:%s==="', tag)
  )
}

wrap_cap <- function(tag, cmd) {
  c(
    sprintf('display "===START:%s==="', tag),
    sprintf("capture noisily %s", cmd),
    sprintf('display "RC_%s=" _rc', tag),
    sprintf('display "===END:%s==="', tag)
  )
}

# ── Example 1 ────────────────────────────────────────────────────────────────

test_that("test: manual example 1 single coefficient against zero", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "regress brate medage c.medage#c.medage i.region",
      "test 3.region=0"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+38803\\.4208\\s+5\\s+7760\\.68416\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+3393\\.39921\\s+44\\s+77\\.1227094\\s+R-squared\\s+=\\s+0\\.9196")
  expect_manual_output_match(res, "medage\\s+-109\\.0958\\s+13\\.52452\\s+-8\\.07\\s+0\\.000\\s+-136\\.3527\\s+-81\\.83892")
  expect_manual_output_match(res, "c\\.medage\\s+1\\.635209\\s+\\.2290536\\s+7\\.14\\s+0\\.000\\s+1\\.173582\\s+2\\.096836")
  expect_manual_output_match(res, "South\\s+7\\.366445\\s+3\\.953335\\s+1\\.86\\s+0\\.069")
  expect_manual_output_match(res, "West\\s+21\\.39679\\s+4\\.650601\\s+4\\.60\\s+0\\.000")
  expect_manual_output_match(res, "_cons\\s+1947\\.611\\s+199\\.8405\\s+9\\.75\\s+0\\.000")
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*44\\)\\s*=\\s*3\\.47")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0691")
})

# ── Examples 2-4: single value, equality, compound linear algebra ────────────

test_that("test: manual examples 2-4 value, equality, and compound expression", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_sec("ex2", "test 2.region=21"),
      wrap_sec("ex3", "test 2.region=4.region"),
      wrap_sec("ex4", "test 2*(2.region-3*(3.region-4.region))=3.region+2.region+6*(4.region-3.region)")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "ex2", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*21")
  expect_section_match(res, "ex2", "F\\(\\s*1,\\s*44\\)\\s*=\\s*1\\.99")
  expect_section_match(res, "ex2", "Prob > F\\s*=\\s*0\\.1654")

  expect_section_match(res, "ex3", "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*4\\.region\\s*=\\s*0")
  expect_section_match(res, "ex3", "F\\(\\s*1,\\s*44\\)\\s*=\\s*2\\.84")
  expect_section_match(res, "ex3", "Prob > F\\s*=\\s*0\\.0989")

  expect_section_match(res, "ex4", "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*3\\.region\\s*=\\s*0")
  expect_section_match(res, "ex4", "F\\(\\s*1,\\s*44\\)\\s*=\\s*5\\.06")
  expect_section_match(res, "ex4", "Prob > F\\s*=\\s*0\\.0295")
})

test_that("test: manual example 3 Ftail with _coef[]", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "display Ftail(1,44,((_coef[2.region]-21)/4.252068)^2)"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\.16544873")
})

# ── Technical note: nonlinear / ratio rejected ───────────────────────────────

test_that("test: manual technical note rejects nonlinear ratio with r(131)", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_cap("ratio", "test 2.region/3.region=2.region+3.region")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_section_rc(res, "ratio", 131)
  expect_section_match(res, "ratio", "not possible with test")
})

# ── Examples 5-6: joint hypotheses and coeflist ──────────────────────────────

test_that("test: manual examples 5a and 6 joint hypotheses and coeflist", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_sec("ex5a", "test (2.region=0) (3.region=0) (4.region=0)"),
      wrap_sec("ex6", "test 2.region 3.region 4.region")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "ex5a", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "ex5a", "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_section_match(res, "ex5a", "\\(\\s*3\\)\\s+4\\.region\\s*=\\s*0")
  expect_section_match(res, "ex5a", "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_section_match(res, "ex5a", "Prob > F\\s*=\\s*0\\.0001")

  expect_section_match(res, "ex6", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "ex6", "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_section_match(res, "ex6", "\\(\\s*3\\)\\s+4\\.region\\s*=\\s*0")
  expect_section_match(res, "ex6", "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_section_match(res, "ex6", "Prob > F\\s*=\\s*0\\.0001")
})

test_that("test: manual example 5b chained equality to zero", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "test 2.region=3.region=4.region=0"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+2\\.region\\s*-\\s*4\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*3\\)\\s+2\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0001")
})

# ── Technical note: accumulate and notest ────────────────────────────────────

test_that("test: manual technical note accumulate", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_sec("acc1", "test 2.region=0"),
      wrap_sec("acc2", "test 3.region=0, accumulate"),
      wrap_sec("acc3", "test 4.region=0, accumulate")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "acc1", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "acc1", "F\\(\\s*1,\\s*44\\)\\s*=\\s*12\\.45")
  expect_section_match(res, "acc1", "Prob > F\\s*=\\s*0\\.0010")

  expect_section_match(res, "acc2", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "acc2", "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_section_match(res, "acc2", "F\\(\\s*2,\\s*44\\)\\s*=\\s*6\\.42")
  expect_section_match(res, "acc2", "Prob > F\\s*=\\s*0\\.0036")

  expect_section_match(res, "acc3", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "acc3", "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_section_match(res, "acc3", "\\(\\s*3\\)\\s+4\\.region\\s*=\\s*0")
  expect_section_match(res, "acc3", "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_section_match(res, "acc3", "Prob > F\\s*=\\s*0\\.0001")
})

test_that("test: manual technical note notest suppresses interim output", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_sec("nt1", "test 2.region=0, notest"),
      wrap_sec("nt2", "test 3.region=0, accumulate notest"),
      wrap_sec("nt3", "test 4.region=0, accumulate")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "nt1", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_no_match(res, "nt1", "F\\(")

  expect_section_match(res, "nt2", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "nt2", "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_section_no_match(res, "nt2", "F\\(")

  expect_section_match(res, "nt3", "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_section_match(res, "nt3", "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_section_match(res, "nt3", "\\(\\s*3\\)\\s+4\\.region\\s*=\\s*0")
  expect_section_match(res, "nt3", "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_section_match(res, "nt3", "Prob > F\\s*=\\s*0\\.0001")
})

# ── Example 7: testparm on census3 factor varlist ────────────────────────────

test_that("test: manual example 7 test i(2/4).region rejected with r(111)", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_cap("err_i", "test i(2/4).region")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_section_rc(res, "err_i", 111)
  expect_section_match(res, "err_i", "i not found")
})

test_that("test: manual example 7 testparm i(2/4).region", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "testparm i(2/4).region"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*3\\)\\s+4\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0001")
})

test_that("test: manual example 7 testparm i.region", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "testparm i.region"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+2\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*3\\)\\s+4\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0001")
})

# ── Examples 7-8: census4 reg2-reg4, reg*, and replay ────────────────────────

test_that("test: manual example 7 census4 test rejects varlist range and omitted var", {
  res <- run_manual_example(
    c(
      'use "census4.dta"',
      "quietly regress brate medage c.medage#c.medage reg2 reg3 reg4",
      wrap_cap("err_dash", "test reg2-reg4"),
      wrap_cap("err_region", "test region reg1 reg2 reg3 reg4")
    ),
    data = c("census4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_section_rc(res, "err_dash", 111)
  expect_section_match(res, "err_dash", "- not found")
  expect_section_rc(res, "err_region", 111)
  expect_section_match(res, "err_region", "region not found")
})

test_that("test: manual example 7 census4 testparm reg2-reg4", {
  res <- run_manual_example(
    c(
      'use "census4.dta"',
      "quietly regress brate medage c.medage#c.medage reg2 reg3 reg4",
      "testparm reg2-reg4"
    ),
    data = c("census4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+reg2\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+reg3\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*3\\)\\s+reg4\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0001")
})

test_that("test: manual examples 7-8 census4 testparm reg* and replay", {
  res <- run_manual_example(
    c(
      'use "census4.dta"',
      "quietly regress brate medage c.medage#c.medage reg2 reg3 reg4",
      wrap_sec("tp_star", "testparm reg*"),
      wrap_sec("replay", "test")
    ),
    data = c("census4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "tp_star", "\\(\\s*1\\)\\s+reg2\\s*=\\s*0")
  expect_section_match(res, "tp_star", "\\(\\s*2\\)\\s+reg3\\s*=\\s*0")
  expect_section_match(res, "tp_star", "\\(\\s*3\\)\\s+reg4\\s*=\\s*0")
  expect_section_match(res, "tp_star", "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_section_match(res, "tp_star", "Prob > F\\s*=\\s*0\\.0001")

  expect_section_match(res, "replay", "\\(\\s*1\\)\\s+reg2\\s*=\\s*0")
  expect_section_match(res, "replay", "\\(\\s*2\\)\\s+reg3\\s*=\\s*0")
  expect_section_match(res, "replay", "\\(\\s*3\\)\\s+reg4\\s*=\\s*0")
  expect_section_match(res, "replay", "F\\(\\s*3,\\s*44\\)\\s*=\\s*8\\.85")
  expect_section_match(res, "replay", "Prob > F\\s*=\\s*0\\.0001")
})

# ── Examples 9-10: equality constraints & redundant/inconsistent drops ───────

test_that("test: manual example 9 pairwise equality and accumulated equality", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      wrap_sec("eq_pair", "test (2.region=3.region) (2.region=4.region)"),
      wrap_sec("acc_eq1", "test 2.region=3.region, notest"),
      wrap_sec("acc_eq2", "test 2.region=4.region, accum")
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "eq_pair", "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*3\\.region\\s*=\\s*0")
  expect_section_match(res, "eq_pair", "\\(\\s*2\\)\\s+2\\.region\\s*-\\s*4\\.region\\s*=\\s*0")
  expect_section_match(res, "eq_pair", "F\\(\\s*2,\\s*44\\)\\s*=\\s*8\\.23")
  expect_section_match(res, "eq_pair", "Prob > F\\s*=\\s*0\\.0009")

  expect_section_match(res, "acc_eq1", "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*3\\.region\\s*=\\s*0")
  expect_section_no_match(res, "acc_eq1", "F\\(")
  expect_section_match(res, "acc_eq2", "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*3\\.region\\s*=\\s*0")
  expect_section_match(res, "acc_eq2", "\\(\\s*2\\)\\s+2\\.region\\s*-\\s*4\\.region\\s*=\\s*0")
  expect_section_match(res, "acc_eq2", "F\\(\\s*2,\\s*44\\)\\s*=\\s*8\\.23")
  expect_section_match(res, "acc_eq2", "Prob > F\\s*=\\s*0\\.0009")
})

test_that("test: manual example 9 chained equality 2.region=3.region=4.region", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "test 2.region=3.region=4.region"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+2\\.region\\s*-\\s*3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+2\\.region\\s*-\\s*4\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*44\\)\\s*=\\s*8\\.23")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0009")
})

test_that("test: manual example 9 redundant constraint dropped", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "test (2.region=3.region) (2.region=4.region) (3.region=4.region)"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Constraint 3 dropped")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*44\\)\\s*=\\s*8\\.23")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0009")
})

test_that("test: manual example 10 testparm i(2/4).region, equal", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "testparm i(2/4).region, equal"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+-\\s*2\\.region\\s*\\+\\s*3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+-\\s*2\\.region\\s*\\+\\s*4\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*44\\)\\s*=\\s*8\\.23")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0009")
})

test_that("test: manual technical note inconsistent constraints drop constraint 2", {
  res <- run_manual_example(
    c(
      'use "census3.dta"',
      "quietly regress brate medage c.medage#c.medage i.region",
      "test (2.region=4.region) (2.region=20) (4.region=21)"
    ),
    data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Constraint 2 dropped")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*44\\)\\s*=\\s*1\\.82")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.1737")
})

# ── Multiple-equation tests after sureg (auto.dta) ───────────────────────────

test_that("test: manual auto sureg cross-equation coefficient tests", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "sureg (price foreign mpg displ) (weight foreign length)",
      wrap_sec("p_for", "test [price]foreign"),
      wrap_sec("pw_for", "test [price]foreign [weight]foreign"),
      wrap_sec("for_all", "test foreign"),
      wrap_sec("len_all", "test length"),
      wrap_sec("mpg_displ", "test mpg=displ"),
      wrap_sec("cross_for", "test [price]foreign = [weight]foreign"),
      wrap_sec("eq_price", "test [price]")
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # sureg summary table (Stata 19 reports chi2, RMSE 2165.321 / 245.2916, R2 0.4537 / 0.8990)
  expect_manual_output_match(res, "price\\s+74\\s+3\\s+2165\\.321\\s+0\\.4537\\s+49\\.64\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+74\\s+2\\s+245\\.2916\\s+0\\.8990\\s+661\\.84\\s+0\\.0000")

  expect_section_match(res, "p_for", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*=\\s*0")
  expect_section_match(res, "p_for", "chi2\\(\\s*1\\)\\s*=\\s*19\\.89")
  expect_section_match(res, "p_for", "Prob > chi2\\s*=\\s*0\\.0000")

  expect_section_match(res, "pw_for", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*=\\s*0")
  expect_section_match(res, "pw_for", "\\(\\s*2\\)\\s+\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "pw_for", "chi2\\(\\s*2\\)\\s*=\\s*31\\.61")
  expect_section_match(res, "pw_for", "Prob > chi2\\s*=\\s*0\\.0000")

  expect_section_match(res, "for_all", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*=\\s*0")
  expect_section_match(res, "for_all", "\\(\\s*2\\)\\s+\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "for_all", "chi2\\(\\s*2\\)\\s*=\\s*31\\.61")
  expect_section_match(res, "for_all", "Prob > chi2\\s*=\\s*0\\.0000")

  expect_section_match(res, "len_all", "\\(\\s*1\\)\\s+\\[weight\\]length\\s*=\\s*0")
  expect_section_match(res, "len_all", "chi2\\(\\s*1\\)\\s*=\\s*403\\.94")
  expect_section_match(res, "len_all", "Prob > chi2\\s*=\\s*0\\.0000")

  expect_section_match(res, "mpg_displ", "\\(\\s*1\\)\\s+\\[price\\]mpg\\s*-\\s*\\[price\\]displacement\\s*=\\s*0")
  expect_section_match(res, "mpg_displ", "chi2\\(\\s*1\\)\\s*=\\s*4\\.85")
  expect_section_match(res, "mpg_displ", "Prob > chi2\\s*=\\s*0\\.0277")

  expect_section_match(res, "cross_for", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "cross_for", "chi2\\(\\s*1\\)\\s*=\\s*23\\.07")
  expect_section_match(res, "cross_for", "Prob > chi2\\s*=\\s*0\\.0000")

  expect_section_match(res, "eq_price", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*=\\s*0")
  expect_section_match(res, "eq_price", "\\(\\s*2\\)\\s+\\[price\\]mpg\\s*=\\s*0")
  expect_section_match(res, "eq_price", "\\(\\s*3\\)\\s+\\[price\\]displacement\\s*=\\s*0")
  expect_section_match(res, "eq_price", "chi2\\(\\s*3\\)\\s*=\\s*49\\.64")
  expect_section_match(res, "eq_price", "Prob > chi2\\s*=\\s*0\\.0000")
})

test_that("test: manual auto sureg [price]mpg = [price]displ", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      "test [price]mpg = [price]displ"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[price\\]mpg\\s*-\\s*\\[price\\]displacement\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*4\\.85")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0277")
})

test_that("test: manual auto sureg [price]: foreign displ", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      "test [price]: foreign displ"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+\\[price\\]displacement\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*2\\)\\s*=\\s*25\\.19")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
})

test_that("test: manual auto sureg ([price]: foreign) ([weight]: foreign)", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      "test ([price]: foreign) ([weight]: foreign)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*=\\s*0")
  expect_manual_output_match(res, "\\(\\s*2\\)\\s+\\[weight\\]foreign\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*2\\)\\s*=\\s*31\\.61")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
})

test_that("test: manual auto sureg [price=weight] without common fails with r(111)", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      wrap_cap("err_diff", "test [price=weight]")
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_section_rc(res, "err_diff", 111)
  expect_section_match(res, "err_diff", "variables differ between equations")
  expect_section_match(res, "err_diff", "option common")
})

test_that("test: manual auto sureg [price=weight], common and cons", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      wrap_sec("common", "test [price=weight], common"),
      wrap_sec("common_cons", "test [price=weight], common cons")
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "common", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "common", "chi2\\(\\s*1\\)\\s*=\\s*23\\.07")
  expect_section_match(res, "common", "Prob > chi2\\s*=\\s*0\\.0000")

  expect_section_match(res, "common_cons", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "common_cons", "\\(\\s*2\\)\\s+\\[price\\]_cons\\s*-\\s*\\[weight\\]_cons\\s*=\\s*0")
  expect_section_match(res, "common_cons", "chi2\\(\\s*2\\)\\s*=\\s*51\\.23")
  expect_section_match(res, "common_cons", "Prob > chi2\\s*=\\s*0\\.0000")
})

test_that("test: manual auto sureg [price=weight]: foreign", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      "test [price=weight]: foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*23\\.07")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
})

# ── Constrained coefficients (coef) ──────────────────────────────────────────

test_that("test: manual auto sureg constrained coefficients with coef", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      "test [price=weight], common coef"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_manual_output_match(res, "chi2\\(\\s*1\\)\\s*=\\s*23\\.07")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Constrained coefficients")

  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-216.4015, 74.06083, -2.92, 0.003, -361.558, -71.2449), tol = 1e-2, label = "constrained foreign")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(-121.5717, 58.36972, -2.08, 0.037, -235.9742, -7.169116), tol = 1e-2, label = "constrained mpg")
  expect_manual_row_approx(res, "^\\s*displacement\\s+", c(7.632566, 3.681114, 2.07, 0.038, 0.4177148, 14.84742), tol = 1e-2, label = "constrained displacement")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(7312.856, 1834.034, 3.99, 0.000, 3718.215, 10907.5), tol = 1e-1, label = "constrained price _cons")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(30.34875, 1.534815, 19.77, 0.000, 27.34057, 33.35693), tol = 1e-2, label = "constrained length")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-2619.719, 302.6632, -8.66, 0.000, -3212.928, -2026.51), tol = 1e-1, label = "constrained weight _cons")
})

# ── Multiple testing (mtest / mtest(b)) ──────────────────────────────────────

test_that("test: manual auto sureg multiple testing with mtest and mtest(b)", {
  res <- run_manual_example(
    c(
      'use "auto.dta"',
      "quietly sureg (price foreign mpg displ) (weight foreign length)",
      wrap_sec("mtest_raw", "test [price=weight], common cons mtest"),
      wrap_sec("mtest_bonf", "test [price=weight], common cons mtest(b)")
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_section_match(res, "mtest_raw", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "mtest_raw", "\\(\\s*2\\)\\s+\\[price\\]_cons\\s*-\\s*\\[weight\\]_cons\\s*=\\s*0")
  expect_section_match(res, "mtest_raw", "chi2\\s+df\\s+p\\s*>\\s*chi2")
  expect_section_match(res, "mtest_raw", "\\(1\\)\\s+23\\.07\\s+1\\s+0\\.0000\\*")
  expect_section_match(res, "mtest_raw", "\\(2\\)\\s+11\\.17\\s+1\\s+0\\.0008\\*")
  expect_section_match(res, "mtest_raw", "All\\s+51\\.23\\s+2\\s+0\\.0000")
  expect_section_match(res, "mtest_raw", "\\*\\s*Unadjusted p-values")

  expect_section_match(res, "mtest_bonf", "\\(\\s*1\\)\\s+\\[price\\]foreign\\s*-\\s*\\[weight\\]foreign\\s*=\\s*0")
  expect_section_match(res, "mtest_bonf", "\\(\\s*2\\)\\s+\\[price\\]_cons\\s*-\\s*\\[weight\\]_cons\\s*=\\s*0")
  expect_section_match(res, "mtest_bonf", "\\(1\\)\\s+23\\.07\\s+1\\s+0\\.0000\\*")
  expect_section_match(res, "mtest_bonf", "\\(2\\)\\s+11\\.17\\s+1\\s+0\\.0017\\*")
  expect_section_match(res, "mtest_bonf", "All\\s+51\\.23\\s+2\\s+0\\.0000")
  expect_section_match(res, "mtest_bonf", "\\*\\s*Bonferroni-adjusted p-values")
})
