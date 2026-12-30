# Stata 19 Multivariate Statistics Reference Manual — mvalpha
# https://www.stata.com/manuals/mvalpha.pdf
# Commands extracted faithfully from the manual examples (8 commands).

test_that("MV manual mvalpha: examples", {
  res <- run_manual_example(
    c(
      "use \"automiss.dta\"",
      "alpha price headroom rep78 trunk weight length turn displ, std",
      "alpha price headroom rep78 trunk weight length turn displ, std item",
      "alpha price headroom rep78 trunk weight length turn displ, std gen(sc)",
      "pwcorr sc price headroom rep78 trunk weight length turn displ",
      "alpha price headroom rep78 trunk weight length turn displ, std item label detail",
      "set linesize 100",
      "alpha price headroom rep78 trunk weight length turn displ, std item label"
    ),
    data = c("automiss")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

