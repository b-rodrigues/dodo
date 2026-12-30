# Stata 19 Multivariate Statistics Reference Manual — mvclusterutility
# https://www.stata.com/manuals/mvclusterutility.pdf
# Commands extracted faithfully from the manual examples (18 commands).

test_that("MV manual mvclusterutility: examples", {
  res <- run_manual_example(
    c(
      "cluster dir",
      "cluster list xyz_slink",
      "cluster list",
      "cluster list a*, vars",
      "cluster renamevar ayz5kmeans g5km",
      "cluster renamevar ayz5kmeans g5km, name(ayz5kmeans)",
      "cluster list ayz5kmeans",
      "cluster use ayz5kmeans",
      "cluster renamevar g grp, prefix",
      "cluster renamevar xyz_slink_ wrk, prefix name(xyz*)",
      "cluster list ayz* xyz*",
      "cluster rename xyz_slink bob",
      "cluster rename ayz* sam",
      "cluster list, type method vars",
      "cluster drop bcx3kmed abc_clink",
      "cluster dir",
      "cluster drop _all",
      "cluster dir"
    ),
    data = character()
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

