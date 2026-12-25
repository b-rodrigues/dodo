# Stata 19 Base Reference Manual — fvrevar
# https://www.stata.com/manuals/rfvrevar.pdf
#
# Examples 1-3 expand factor-variable and time-series varlists:
#   fvrevar i.rep78 mpg turn
#   fvrevar i(2,3)bn.rep78 mpg
#   list rep78 `r(varlist)' in 1/5
#   fvrevar i(2,3)bn.rep78 mpg, list
#   tsset t
#   fvrevar c.turn#i(2,3).rep78 L.mpg
#   fvrevar c.turn#i(2,3).rep78 L.mpg, tsonly

test_that("fvrevar: manual examples 1-3 expand factor and time-series varlists", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "fvrevar i.rep78 mpg turn",
      "display \"FV1=`r(varlist)'\"",
      "fvrevar i(2,3)bn.rep78 mpg",
      "display \"FV2=`r(varlist)'\"",
      "list rep78 `r(varlist)' in 1/5",
      "fvrevar i(2,3)bn.rep78 mpg, list",
      "display \"FV2LIST=`r(varlist)'\"",
      "generate t = _n",
      "tsset t",
      "fvrevar c.turn#i(2,3).rep78 L.mpg",
      "display \"FV3=`r(varlist)'\"",
      "fvrevar c.turn#i(2,3).rep78 L.mpg, tsonly",
      "display \"FV3TS=`r(varlist)'\""
    ),
    data = "auto2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  fv1 <- strsplit(manual_tag(res, "FV1"), "\\s+")[[1]]
  expect_length(fv1, 7)
  expect_identical(tail(fv1, 2), c("mpg", "turn"))

  fv2 <- strsplit(manual_tag(res, "FV2"), "\\s+")[[1]]
  expect_length(fv2, 3)
  expect_identical(fv2[3], "mpg")

  expect_manual_output_match(res, "Average\\s+0\\s+1\\s+22")
  expect_manual_output_match(res, "Average\\s+0\\s+1\\s+17")
  expect_manual_output_match(res, "\\.\\s+\\.\\s+\\.\\s+22")
  expect_manual_output_match(res, "Average\\s+0\\s+1\\s+20")
  expect_manual_output_match(res, "Good\\s+0\\s+0\\s+15")

  base_names <- strsplit(manual_tag(res, "FV2LIST"), "\\s+")[[1]]
  expect_setequal(base_names, c("mpg", "rep78"))

  fv3 <- strsplit(manual_tag(res, "FV3"), "\\s+")[[1]]
  expect_length(fv3, 3)

  fv3ts <- strsplit(manual_tag(res, "FV3TS"), "\\s+")[[1]]
  expect_length(fv3ts, 3)
  expect_identical(fv3ts[1:2], c("2.rep78#c.turn", "3.rep78#c.turn"))
})
