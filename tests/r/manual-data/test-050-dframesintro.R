# Stata 19 Data Management Reference Manual — dframesintro
# https://www.stata.com/manuals/dframesintro.pdf
#
#   use another_dataset                   // you load a dataset
#   // you do what needs doing
#   frame change default                   // you switch back
#   frame drop interruption                // you delete the new frame
#   frame copy default subtask            // create & copy current data to new frame
#   frame change subtask                  // switch to the new frame
#   sort weight foreign                   // begin result calculation
#   omitted steps
#   keep if mark1 | mark2                 // drop observations!
#   omitted steps
#   regress dmpg dw if mod(_n,2)          // calculate troublesome value
#   frame change default                  // switch back to previous frame
#   gen dwc = cond(foreign,_b[dw],0)      // save result in yourdata.dta
#   frame drop subtask                    // drop new frame
#   use persons
#   frame create uscounties
#   frame uscounties: use uscounties
#   frlink m:1 countyid, frame(uscounties)
#   frget med_income nschools, from(uscounties)
#   regress income med_income nschools educ age
#   frame create results b1coverage b2coverage
#   frame post results (exp1 ) (exp2 )
#   frame results: save filename
#   frame change results
#   summarize
#   query memory
#   set max_preservemem 2g
#   set max_preservemem 2g, permanently
#   use "auto.dta"
#   frame
#   frame rename default genesis
#   frame

test_that("dframesintro: manual example output", {
  res <- run_manual_example(
    c(
      "use another_dataset                   // you load a dataset",
      "// you do what needs doing",
      "frame change default                   // you switch back",
      "frame drop interruption                // you delete the new frame",
      "frame copy default subtask            // create & copy current data to new frame",
      "frame change subtask                  // switch to the new frame",
      "sort weight foreign                   // begin result calculation",
      "omitted steps",
      "keep if mark1 | mark2                 // drop observations!",
      "omitted steps",
      "regress dmpg dw if mod(_n,2)          // calculate troublesome value",
      "frame change default                  // switch back to previous frame",
      "gen dwc = cond(foreign,_b[dw],0)      // save result in yourdata.dta",
      "frame drop subtask                    // drop new frame",
      "use persons",
      "frame create uscounties",
      "frame uscounties: use uscounties",
      "frlink m:1 countyid, frame(uscounties)",
      "frget med_income nschools, from(uscounties)",
      "regress income med_income nschools educ age",
      "frame create results b1coverage b2coverage",
      "frame post results (exp1 ) (exp2 )",
      "frame results: save filename",
      "frame change results",
      "summarize",
      "query memory",
      "set max_preservemem 2g",
      "set max_preservemem 2g, permanently",
      "use \"auto.dta\"",
      "frame",
      "frame rename default genesis",
      "frame"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframesintro: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

