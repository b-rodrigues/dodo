# Stata 19 Base Reference Manual — mfp
# https://www.stata.com/manuals/rmfp.pdf
#
#   use "brcancer.dta"
#   stset rectime, fail(censrec)
#   mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr
#   mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon
#   use "brcancer,.dta", clear
#   stset rectime, fail(censrec)
#   mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon, nohr

test_that("mfp: manual example output", {
  res <- run_manual_example(
    c(
      "use \"brcancer.dta\"",
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1): stcox x1 x2 x3 x4a x4b x5 x6 x7 hormon, nohr",
      "mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon",
      "use \"brcancer,.dta\", clear",
      "stset rectime, fail(censrec)",
      "mfp, alpha(.05) select(.05, hormon:1) df(x5e:2) xpowers(x5e:0.5 1 2 3): stcox x1 x2 x3 x4a x4b x5e x6 x7 hormon, nohr"
    )
    , data = c("brcancer", "brcancer,")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Lin\\.\\s+3471\\.637\\s+29\\.393\\s+0\\.000\\+\\s+1")
  expect_manual_output_match(res, "FP1\\s+3449\\.203\\s+6\\.959\\s+0\\.031\\+\\s+0")
  expect_manual_output_match(res, "Final\\s+3442\\.244\\s+\\.5\\s+3")
  expect_manual_output_match(res, "Lin\\.\\s+3442\\.244\\s+8\\.048\\s+0\\.045\\+\\s+1")
})

test_that("mfp: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("brcancer")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 686L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

