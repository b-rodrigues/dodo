# Stata 19 Multivariate Statistics Reference Manual — mvclusternotes
# https://www.stata.com/manuals/mvclusternotes.pdf
# Commands extracted faithfully from the manual examples (14 commands).

test_that("MV manual mvclusternotes: examples", {
  res <- run_manual_example(
    c(
      "cluster dir",
      "cluster note sngabs : I used single linkage with absolute value distance",
      "cluster note sngeuc : Euclidean distance and single linkage",
      "cluster note kmn3abs : This has the kmeans cluster results for 3 groups",
      "cluster notes",
      "cluster note k* : Verify that observation 5 is correct. I am suspicious that there was a typographical error or instrument failure in recording the information.",
      "cluster notes kmn3abs",
      "cluster note *euc : All of Sam's data looks wrong to me.",
      "cluster note *euc : I think Sam should be fired.",
      "cluster notes sng?*",
      "cluster note sngeuc : Ask Jennifer to help Sam reevaluate his data.",
      "cluster note sngeuc",
      "cluster note drop sngeuc in 2/3",
      "cluster notes kmn3abs s*"
    ),
    data = character()
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

