# Stata 19 Data Management Reference Manual — rename group
# https://www.stata.com/manuals/drenamegroup.pdf
#
# The manual defines rename group through a numbered list of rules. These tests
# exercise representative rules with synthetic variables.

describe_var_order <- function(res) {
  lines <- res$lines
  hits <- grep(
    "^\\s+[A-Za-z_][A-Za-z0-9_]*\\s+(byte|int|long|float|double|str[0-9]+|strL|alias)\\b",
    lines, value = TRUE
  )
  trimws(sub("^\\s+(\\S+).*", "\\1", hits))
}

test_that("drenamegroup: manual rules 2-5 rename groups and swap names", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate stat = 1",
    "generate inc = 2",
    "rename (stat inc) (status income)",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_order(res), c("status", "income"))

  res2 <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate a = 1",
    "generate b = 2",
    "generate c = 3",
    "rename (a b c) (c b a)",
    "describe"
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_equal(describe_var_order(res2), c("c", "b", "a"))
})

test_that("drenamegroup: manual rule 6 uses * wildcards", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate janstat = 1",
    "generate janinc = 2",
    "rename jan* *1",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_order(res), c("stat1", "inc1"))

  res2 <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate janstat = 1",
    "generate janinc = 2",
    "rename jan* *",
    "describe"
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_equal(describe_var_order(res2), c("stat", "inc"))
})

test_that("drenamegroup: manual rules 11-12 add prefixes/suffixes and number", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate status = 1",
    "generate bp = 2",
    "generate time = 3",
    "rename (status bp time) admit=",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_order(res), c("admitstatus", "admitbp", "admittime"))

  res2 <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate v1 = 1",
    "generate v2 = 2",
    "generate v10 = 3",
    "rename v# stat#",
    "describe"
  ))
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)
  expect_equal(describe_var_order(res2), c("stat1", "stat2", "stat10"))
})

test_that("drenamegroup: manual rule 18 addnumber numbers a group", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate a = 1",
    "generate b = 2",
    "generate c = 3",
    "rename (a b c) v#, addnumber",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_order(res), c("v1", "v2", "v3"))
})

test_that("drenamegroup: manual rule 16 renumber resequences variables", {
  res <- run_manual_example(c(
    "clear",
    "set obs 1",
    "generate v9 = 1",
    "generate v10 = 2",
    "generate v8 = 3",
    "rename v# v#, renumber",
    "describe"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(describe_var_order(res), c("v1", "v2", "v3"))
})
