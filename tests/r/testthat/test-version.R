test_that("--stata-version defaults to 19 and rejects unsupported versions", {
  # Default is Stata 19 (numeric scalars)
  res_default <- run_do_string(
    c(
      "assert c(stata_version) == 19",
      "assert c(version) == 19",
      "version"
    ),
    quiet = FALSE
  )
  on.exit(unlink(res_default$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_default$status, 0L, info = res_default$output)
  expect_identical(trimws(res_default$lines), "version 19")

  # Explicit --stata-version 19 succeeds
  workdir <- tempfile("dodo-ver-19-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)
  script <- file.path(workdir, "test.do")
  writeLines("assert c(stata_version) == 19", script)

  res_19 <- run_dodo(script, workdir = workdir, extra_args = c("--stata-version", "19"))
  expect_identical(res_19$status, 0L, info = res_19$output)

  # Unsupported versions are rejected clearly
  res_bad <- run_dodo(script, workdir = workdir, extra_args = c("--stata-version", "13"))
  expect_true(res_bad$status != 0L)
  expect_match(res_bad$output, "supported", ignore.case = TRUE)
})

test_that("in-script version # and version #: command update c(version) per [P] version", {
  res <- run_do_string(
    c(
      "assert c(stata_version) == 19",
      "assert c(version) == 19",
      "version 14: display c(version)",
      "assert c(version) == 19",
      "version 14",
      "assert c(version) == 14",
      "assert c(stata_version) == 19",
      "version"
    ),
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_identical(trimws(res$lines), c("14", "version 14"))

  # Requesting a version newer than c(stata_version) errors
  res_future <- run_do_string("version 20")
  on.exit(unlink(res_future$workdir, recursive = TRUE), add = TRUE)
  expect_true(res_future$status != 0L)
  expect_match(res_future$output, "version 20", ignore.case = TRUE)
})
