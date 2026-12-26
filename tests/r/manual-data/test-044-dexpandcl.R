# Stata 19 Data Management Reference Manual — expandcl
# https://www.stata.com/manuals/dexpandcl.pdf
#
# Example 1:
#   use "expclxmpl.dta"
#   list, sepby(cl)
#   expandcl n, generate(newcl) cluster(cl)
#   sort newcl cl x
#   list, sepby(newcl)

test_that("dexpandcl: manual example 1 expands clusters consistently", {
  res <- run_manual_example(
    c(
      "use \"expclxmpl.dta\"",
      "list, sepby(cl)",
      "expandcl n, generate(newcl) cluster(cl)",
      "sort newcl cl x",
      "list, sepby(newcl)"
    ),
    data = c("expclxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+10\\s+1\\s+-1")
  expect_manual_output_match(res, "12\\.\\s+60\\s+12\\s+\\.")
  expect_manual_output_match(res, "1\\.\\s+10\\s+1\\s+-1\\s+1")
  expect_manual_output_match(res, "3\\.\\s+20\\s+3\\s+0\\s+2")
  expect_manual_output_match(res, "9\\.\\s+40\\s+7\\s+2\\.7\\s+5")
  expect_manual_output_match(res, "19\\.\\s+60\\s+11\\s+\\.\\s+10")
  expect_manual_output_match(res, "20\\.\\s+60\\s+12\\s+\\.\\s+10")
})

test_that("dexpandcl: R oracle reproduces the cluster expansion counts", {
  d <- manual_read_df("expclxmpl")
  expect_equal(nrow(d), 12L)
  cluster_n <- tapply(d$n, d$cl, function(z) unique(z))
  expect_equal(as.numeric(cluster_n), c(-1, 0, 1, 2.7, 3, NA), tolerance = 1e-5)
  reps <- vapply(cluster_n, function(z) {
    if (is.na(z)) 1 else if (z <= 1) 1 else ceiling(z)
  }, numeric(1))
  expect_equal(as.numeric(reps), c(1, 1, 1, 3, 3, 1))
  expect_equal(sum(reps * as.numeric(table(d$cl))), 20L)
})
