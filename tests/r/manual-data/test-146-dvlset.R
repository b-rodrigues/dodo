# Stata 19 Data Management Reference Manual — vl set
# https://www.stata.com/manuals/dvlset.pdf
#
# Remarks examples:
#   vl move (q31) vlcategorical
#   vl move vluncertain vlcategorical
#   vl move vluncertain vlother
#   vl drop (varlist), system
#   vl drop vluncertain
#   vl create mycat = vlcategorical
#   vl create mycont = vlcontinuous
#   vl clear, system
#   display "$vlcategorical"
#   summarize $vlcontinuous
#   regress y i.($vlcategorical) $vlcontinuous
#   vl rebuild

test_that("dvlset: manual example moves rep78 and all vluncertain variables", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl move (rep78) vlcontinuous",
    "display \"CAT=\" \"$vlcategorical\"",
    "display \"CONT=\" \"$vlcontinuous\"",
    "vl move vluncertain vlcontinuous",
    "display \"CONT2=\" \"$vlcontinuous\"",
    "display \"UNC=\" \"$vluncertain\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: 1 variable specified and 1 variable moved\\.")
  expect_manual_output_match(res, "note: 7 variables specified and 7 variables moved\\.")
  expect_equal(manual_tag(res, "CAT"), "foreign")
  expect_match(manual_tag(res, "CONT"), "^headroom gear_ratio rep78$")
  expect_match(manual_tag(res, "CONT2"), "price")
  expect_match(manual_tag(res, "CONT2"), "displacement")
  expect_match(manual_tag(res, "CONT2"), "rep78")
  expect_equal(manual_tag(res, "UNC"), "")
})

test_that("dvlset: manual example moves vluncertain to vlcategorical", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl move vluncertain vlcategorical",
    "display \"CAT=\" \"$vlcategorical\"",
    "display \"UNC=\" \"$vluncertain\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: 7 variables specified and 7 variables moved\\.")
  cat_tag <- manual_tag(res, "CAT")
  expect_match(cat_tag, "rep78")
  expect_match(cat_tag, "foreign")
  expect_match(cat_tag, "price")
  expect_match(cat_tag, "displacement")
  expect_equal(manual_tag(res, "UNC"), "")
})

test_that("dvlset: manual example moves vluncertain to vlother and drops variables", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl move vluncertain vlother",
    "display \"OTHER=\" \"$vlother\"",
    "display \"UNC=\" \"$vluncertain\"",
    "vl drop (rep78), system",
    "display \"CAT=\" \"$vlcategorical\"",
    "vl drop vluncertain",
    "display \"UNC2=\" \"$vluncertain\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: 7 variables specified and 7 variables moved\\.")
  expect_match(manual_tag(res, "OTHER"), "price")
  expect_match(manual_tag(res, "OTHER"), "displacement")
  expect_equal(manual_tag(res, "UNC"), "")
  expect_equal(manual_tag(res, "CAT"), "foreign")
  expect_equal(manual_tag(res, "UNC2"), "")
})

test_that("dvlset: manual example creates user lists and clears system lists", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "vl create mycat = vlcategorical",
    "vl create mycont = vlcontinuous",
    "display \"MYCAT=\" \"$mycat\"",
    "display \"MYCONT=\" \"$mycont\"",
    "vl clear, system",
    "vl dir",
    "display \"SYS=\" \"$vlcategorical\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "note: \\$mycat initialized with 2 variables\\.")
  expect_manual_output_match(res, "note: \\$mycont initialized with 2 variables\\.")
  expect_match(manual_tag(res, "MYCAT"), "^rep78 foreign$|^foreign rep78$")
  expect_match(manual_tag(res, "MYCONT"), "^headroom gear_ratio$")
  expect_equal(manual_tag(res, "SYS"), "")
  expect_manual_output_match(res, "\\$mycat\\s+2")
  expect_manual_output_match(res, "\\$mycont\\s+2")
})

test_that("dvlset: manual example uses system lists with summarize and regress", {
  res <- run_manual_example(c(
    "use \"auto.dta\"",
    "vl set, nonotes",
    "generate y = mpg",
    "display \"CAT=\" \"$vlcategorical\"",
    "summarize $vlcontinuous",
    "regress y i.($vlcategorical) $vlcontinuous",
    "vl rebuild"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_match(manual_tag(res, "CAT"), "^rep78 foreign$|^foreign rep78$")
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean\\s+Std\\. dev\\.?\\s+Min\\s+Max")
  expect_manual_output_match(res, "headroom\\s+74\\s+")
  expect_manual_output_match(res, "gear_ratio\\s+74\\s+")
  expect_manual_output_match(res, "Number of obs\\s+=\\s+74|Number of obs\\s+")
  expect_manual_output_match(res, "Rebuilding vl macros \\.\\.\\.")
})
