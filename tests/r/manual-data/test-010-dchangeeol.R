# Stata 19 Data Management Reference Manual — changeeol
# https://www.stata.com/manuals/dchangeeol.pdf
#
# Examples:
#   changeeol orig.txt newcopy.txt, eol(windows)
#   changeeol orig.txt newcopy.txt, eol(unix)
#   changeeol orig.txt newcopy.txt, eol(mac)
#   changeeol orig.txt newcopy.txt, eol(classicmac)

eol_types <- list(
  windows = as.raw(c(0x0d, 0x0a)),
  unix = as.raw(0x0a),
  mac = as.raw(0x0a),
  classicmac = as.raw(0x0d)
)

test_that("dchangeeol: manual examples convert original.txt", {
  for (eol in names(eol_types)) {
    res <- run_manual_example(
      sprintf("changeeol orig.txt newcopy.txt, eol(%s)", eol),
      files = list("orig.txt" = c("alpha", "beta", "gamma"))
    )
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L,
                     info = paste0("eol(", eol, "):\n", res$output))
  }
})

test_that("dchangeeol: R oracle validates converted line-ending bytes", {
  for (eol in names(eol_types)) {
    res <- run_manual_example(
      sprintf("changeeol orig.txt newcopy.txt, eol(%s)", eol),
      files = list("orig.txt" = c("alpha", "beta", "gamma"))
    )
    on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
    expect_identical(res$status, 0L, info = res$output)
    out_path <- file.path(res$workdir, "newcopy.txt")
    expect_true(file.exists(out_path))
    if (!file.exists(out_path)) next
    bytes <- readBin(out_path, what = "raw", n = 1000)
    sep <- eol_types[[eol]]
    expected <- as.raw(unlist(lapply(c("alpha", "beta"),
                                     function(x) c(charToRaw(x), sep))))
    expected <- c(expected, charToRaw("gamma"), sep)
    expect_equal(bytes, expected, info = paste0("eol(", eol, ")"))
  }
})
