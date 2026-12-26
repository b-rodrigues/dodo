# Stata 19 Data Management Reference Manual — copy
# https://www.stata.com/manuals/dcopy.pdf
#
# The manual's Mac/Unix examples copy files between local directories:
#   copy orig.dta newcopy.dta
#   copy mydir/orig.dta .
#   copy "my document" "copy of document"
# (The ../mydir and URL examples require paths outside the workdir or network
# access, so they are exercised here only through local workdir fixtures.)

copy_cases <- list(
  list(cmd = "copy orig.dta newcopy.dta",
       files = list("orig.dta" = c("original", "data")),
       src = "orig.dta", out = "newcopy.dta"),
  list(cmd = "copy mydir/orig.dta .",
       files = list("mydir/orig.dta" = c("nested", "file")),
       src = "mydir/orig.dta", out = "orig.dta"),
  list(cmd = "copy \"my document\" \"copy of document\"",
       files = list("my document" = c("a document")),
       src = "my document", out = "copy of document")
)

test_that("dcopy: manual local copy examples create identical files", {
  for (case in copy_cases) {
    res <- run_manual_example(case$cmd, files = case$files)
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L,
                     info = paste(case$cmd, "\n", res$output))
  }
})

test_that("dcopy: R oracle verifies copied bytes match the sources", {
  for (case in copy_cases) {
    res <- run_manual_example(case$cmd, files = case$files)
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L, info = res$output)
    src_path <- file.path(res$workdir, case$src)
    out_path <- file.path(res$workdir, case$out)
    expect_true(file.exists(out_path), info = case$cmd)
    if (!file.exists(out_path)) next
    expect_equal(
      readBin(out_path, "raw", n = file.info(out_path)$size),
      readBin(src_path, "raw", n = file.info(src_path)$size),
      info = case$cmd
    )
  }
})
