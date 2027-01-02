# Stata 19 Multivariate Statistics Reference Manual — mvclusterutility
# https://www.stata.com/manuals/mvclusterutility.pdf

test_that("MV manual mvclusterutility: examples", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\", clear",
      "cluster singlelinkage mpg weight in 1/15, name(xyz_slink)",
      "cluster kmeans mpg weight in 1/15, k(5) name(ayz5kmeans)",
      "cluster kmedians mpg weight in 1/15, k(3) name(bcx3kmed)",
      "cluster completelinkage mpg weight in 1/15, name(abc_clink)",
      "cluster dir",
      "cluster list xyz_slink",
      "cluster list",
      "cluster list a*, vars",
      "cluster renamevar ayz5kmeans g5km",
      "cluster renamevar g5km ayz5kmeans, name(ayz5kmeans)",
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
    data = c("auto")
  )
  expect_identical(res$status, 0L, info = res$output)
})
