# Stata 19 Base Reference Manual — nlsur
# https://www.stata.com/manuals/rnlsur.pdf
#
#   use "petridish.dta"

test_that("nlsur: manual example output", {
  res <- run_manual_example(
    c(
      'use "petridish.dta", clear',
      "nlsur (p1 = {b1}*{b2}^t) (p2 = {g1}*{g2}^t)"
    ),
    data = c("petridish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(obs = 25\\)")
  expect_manual_output_match(res, "p1\\s+25\\s+2\\s+\\.4337019\\s+0\\.9734\\*")
  expect_manual_output_match(res, "p2\\s+25\\s+2\\s+\\.3783479\\s+0\\.9776\\*")
  expect_manual_output_match(res, "/b1\\s+\\.3926631\\s+\\.064203")
  expect_manual_output_match(res, "/b2\\s+1\\.119593\\s+\\.0088999")
  expect_manual_output_match(res, "/g1\\s+\\.5090441\\s+\\.0669495")
  expect_manual_output_match(res, "/g2\\s+1\\.102315\\s+\\.0072183")
})

