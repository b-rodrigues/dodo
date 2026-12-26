# Stata 19 Data Management Reference Manual — shell
# https://www.stata.com/manuals/dshell.pdf
#
# Example (Unix):
#   !mv try15.dta final.dta
#   shell mv try15.dta final.dta
#   shell echo ...
#
# The winexec examples launch GUI programs and are not runnable headless.

test_that("dshell: manual example renames a file via ! and shell", {
  res <- run_manual_example(
    c(
      "!mv try15.dta final.dta",
      "shell test -f final.dta && echo MOVED",
      "shell test ! -f try15.dta && echo GONE"
    ),
    files = list("try15.dta" = "dummy")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "MOVED")
  expect_manual_output_match(res, "GONE")
})

test_that("dshell: manual example routes shell output back to Stata", {
  res <- run_manual_example(c(
    "shell echo SHELLOK",
    "!echo BANGOK"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "SHELLOK")
  expect_manual_output_match(res, "BANGOK")
})
