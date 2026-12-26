# Stata 19 Base Reference Manual — logitpostestimation
# https://www.stata.com/manuals/rlogitpostestimation.pdf
#
#   use "repair.dta"
#   logit foreign b3.repair
#   predict p
#   summarize foreign p
#   predict p2, rules
#   summarize foreign p p2
#   predict p3, asif
#   summarize foreign p p2 p3

test_that("logitpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"repair.dta\"",
      "logit foreign b3.repair",
      "predict p",
      "summarize foreign p",
      "predict p2, rules",
      "summarize foreign p p2",
      "predict p3, asif",
      "summarize foreign p p2 p3"
    )
    , data = c("repair")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "foreign\\s+58\\s+\\.2068966\\s+\\.4086186\\s+0\\s+1")
  expect_manual_output_match(res, "p\\s+48\\s+\\.25\\s+\\.1956984\\s+\\.1\\s+\\.5")
  expect_manual_output_match(res, "p2\\s+58\\s+\\.2068966\\s+\\.2016268\\s+0\\s+\\.5")
  # Approx (1e-6): last-digit rounding (.2931034 vs .2931035).
  expect_manual_row_approx(res, "^\\s*p3\\s+", c(58, 0.2931035, 0.2016268, 0.1, 0.5), tol = 1e-6)
})

