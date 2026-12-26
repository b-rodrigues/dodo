# Stata 19 Base Reference Manual — symmetry
# https://www.stata.com/manuals/rsymmetry.pdf
#
#   use "iran.dta"
#   describe
#   list in 1/5
#   symmetry before after
#   symmetry before after, contrib exact mh notable

test_that("symmetry: manual example output", {
  res <- run_manual_example(
    c(
      "use \"iran.dta\"",
      "describe",
      "list in 1/5",
      "symmetry before after",
      "symmetry before after, contrib exact mh notable"
    )
    , data = c("iran")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Agree\\s+47\\s+56\\s+38\\s+141")
  expect_manual_output_match(res, "Disagree\\s+28\\s+61\\s+31\\s+120")
  expect_manual_output_match(res, "Unsure\\s+26\\s+47\\s+10\\s+83")
  expect_manual_output_match(res, "Total\\s+101\\s+164\\s+79\\s+344")
  expect_manual_output_match(res, "Symmetry \\(asymptotic\\)\\s+14\\.87\\s+3\\s+0\\.0019")
  expect_manual_output_match(res, "Marginal homogeneity \\(Stuart-\\s*Maxwell\\)\\s+14\\.78\\s+2\\s+0\\.0006")
  expect_manual_output_match(res, "n1_2 & n2_1\\s+9\\.3333")
  expect_manual_output_match(res, "n1_3 & n3_1\\s+2\\.2500")
  expect_manual_output_match(res, "n2_3 & n3_2\\s+3\\.2821")
  expect_manual_output_match(res, "Marginal homogeneity \\(Bickenboller\\)\\s+13\\.53\\s+2\\s+0\\.0012")
  expect_manual_output_match(res, "Marginal homogeneity \\(no diagonals\\)\\s+15\\.25\\s+2\\s+0\\.0005")
  expect_manual_output_match(res, "Symmetry \\(exact significance probability\\)\\s+0\\.0018")
})

