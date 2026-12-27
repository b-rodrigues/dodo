# Stata 19 Data Management Reference Manual — merge
# https://www.stata.com/manuals/dmerge.pdf
#
# Example 1: A 1:1 merge
# Example 2: Requiring matches
# Example 3: Keeping just the matches
# Example 4: Many-to-one matches
# Examples 5-7: overlapping variables, update, update replace

test_that("dmerge: manual example 1 performs the autosize/autoexpense 1:1 merge", {
  res <- run_manual_example(
    c(
      "use \"autosize.dta\"",
      "list",
      "use \"autoexpense.dta\"",
      "list",
      "use \"autosize.dta\"",
      "merge 1:1 make using \"autoexpense.dta\"",
      "list"
    ),
    data = c("autosize", "autoexpense")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Toyota Celica\\s+2,410\\s+174")
  expect_manual_output_match(res, "Plym\\. Arrow\\s+5,899|Toyota Celica\\s+5,899\\s+18")
  expect_manual_output_match(res, "Not matched\\s+1")
  expect_manual_output_match(res, "from master\\s+1\\s+\\(_merge==1\\)")
  expect_manual_output_match(res, "from using\\s+0\\s+\\(_merge==2\\)")
  expect_manual_output_match(res, "Matched\\s+5\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "BMW 320i\\s+2,650\\s+177\\s+9,735\\s+25\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "Cad\\. Seville\\s+4,290\\s+204\\s+15,906\\s+21\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "Datsun 210\\s+2,020\\s+165\\s+4,589\\s+35\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "Plym\\. Arrow\\s+3,260\\s+170\\s+\\.\\s+\\.\\s+Master only \\(1\\)")
  expect_manual_output_match(res, "Pont\\. Grand Prix\\s+3,210\\s+201\\s+5,222\\s+19\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "Toyota Celica\\s+2,410\\s+174\\s+5,899\\s+18\\s+Matched \\(3\\)")
})

test_that("dmerge: manual example 2 assert(match) reports r(9) and the mismatch", {
  res <- run_manual_example(
    c(
      "use \"autosize.dta\", clear",
      "merge 1:1 make using \"autoexpense.dta\", assert(match)"
    ),
    data = c("autosize", "autoexpense")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_false(identical(res$status, 0L))
  expect_manual_output_match(res, "merge: after merge, not all observations matched")
  expect_manual_output_match(res, "\\(merged result left in memory\\)")
  expect_manual_output_match(res, "r\\(9\\)")

  res2 <- run_manual_example(
    c(
      "use \"autosize.dta\", clear",
      "capture merge 1:1 make using \"autoexpense.dta\", assert(match)",
      "tabulate _merge",
      "list if _merge < 3"
    ),
    data = c("autosize", "autoexpense")
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "Master only \\(1\\)\\s+1\\s+16\\.67\\s+16\\.67")
  expect_manual_output_match(res2, "Matched \\(3\\)\\s+5\\s+83\\.33\\s+100\\.00")
  expect_manual_output_match(res2, "Total\\s+6\\s+100\\.00")
  expect_manual_output_match(res2, "6\\.\\s+Plym\\. Arrow\\s+3,260\\s+170\\s+\\.\\s+\\.\\s+Master only \\(1\\)")
})

test_that("dmerge: manual example 3 keeps only matched observations with no _merge", {
  res <- run_manual_example(
    c(
      "use \"autosize.dta\", clear",
      "merge 1:1 make using \"autoexpense.dta\", keep(match) nogenerate",
      "list"
    ),
    data = c("autosize", "autoexpense")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Not matched\\s+0")
  expect_manual_output_match(res, "Matched\\s+5")
  expect_manual_output_match(res, "BMW 320i\\s+2,650\\s+177\\s+9,735\\s+25")
  expect_manual_output_match(res, "Cad\\. Seville\\s+4,290\\s+204\\s+15,906\\s+21")
  expect_manual_output_match(res, "Datsun 210\\s+2,020\\s+165\\s+4,589\\s+35")
  expect_manual_output_match(res, "Pont\\. Grand Prix\\s+3,210\\s+201\\s+5,222\\s+19")
  expect_manual_output_match(res, "Toyota Celica\\s+2,410\\s+174\\s+5,899\\s+18")
  expect_manual_output_no_match(res, "Plym\\. Arrow")
  expect_manual_output_match(res, "make\\s+weight\\s+length\\s+price\\s+mpg\\s*$")
})

test_that("dmerge: manual example 4 performs the sforce/dollars m:1 merge", {
  res <- run_manual_example(
    c(
      "use \"sforce.dta\", clear",
      "list",
      "use \"dollars.dta\"",
      "list",
      "use \"sforce.dta\", clear",
      "merge m:1 region using \"dollars.dta\"",
      "list"
    ),
    data = c("sforce", "dollars")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "N Cntrl\\s+Krantz\\s+419,472\\s+227,677\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "N Cntrl\\s+Phipps\\s+419,472\\s+227,677\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "NE\\s+Ecklund\\s+360,523\\s+138,097\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "South\\s+Anderson\\s+532,399\\s+330,499\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "West\\s+Charles\\s+310,565\\s+165,348\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "Not matched\\s+0")
  expect_manual_output_match(res, "Matched\\s+12\\s+\\(_merge==3\\)")
})

test_that("dmerge: manual example 5 keeps master overlapping values by default", {
  res <- run_manual_example(
    c(
      "use \"overlap1.dta\", clear",
      "merge m:1 id using \"overlap2.dta\"",
      "list, sepby(id)"
    ),
    data = c("overlap1", "overlap2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Not matched\\s+2")
  expect_manual_output_match(res, "from master\\s+1\\s+\\(_merge==1\\)")
  expect_manual_output_match(res, "from using\\s+1\\s+\\(_merge==2\\)")
  expect_manual_output_match(res, "Matched\\s+14\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "1\\s+2\\s+1\\s+\\.\\s+11\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "1\\s+4\\s+\\.\\s+2\\s+11\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "2\\s+5\\s+\\.a\\s+1\\s+12\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "10\\s+1\\s+5\\s+8\\s+\\.\\s+Master only \\(1\\)")
  expect_manual_output_match(res, "20\\s+\\.\\s+1\\s+1\\s+18\\s+Using only \\(2\\)")
})

test_that("dmerge: manual example 6 updates missing values with merge codes 3/4/5", {
  res <- run_manual_example(
    c(
      "use \"overlap1.dta\", clear",
      "merge m:1 id using \"overlap2.dta\", update",
      "list, sepby(id)",
      "tabulate _merge"
    ),
    data = c("overlap1", "overlap2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "not updated\\s+5\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "missing updated\\s+4\\s+\\(_merge==4\\)")
  expect_manual_output_match(res, "nonmissing conflict\\s+5\\s+\\(_merge==5\\)")
  expect_manual_output_match(res, "1\\s+2\\s+1\\s+1\\s+11\\s+Missing updated \\(4\\)")
  expect_manual_output_match(res, "1\\s+3\\s+1\\s+2\\s+11\\s+Nonmissing conflict \\(5\\)")
  expect_manual_output_match(res, "2\\s+5\\s+\\.\\s+1\\s+12\\s+Missing updated \\(4\\)")
  expect_manual_output_match(res, "3\\s+3\\s+\\.\\s+\\.a\\s+14\\s+Missing updated \\(4\\)")
  expect_manual_output_match(res, "3\\s+4\\s+\\.\\s+\\.a\\s+14\\s+Missing updated \\(4\\)")
})

test_that("dmerge: manual example 7 update replace replaces conflicting values too", {
  res <- run_manual_example(
    c(
      "use \"overlap1.dta\", clear",
      "merge m:1 id using \"overlap2.dta\", update replace",
      "list, sepby(id)"
    ),
    data = c("overlap1", "overlap2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "not updated\\s+5\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "missing updated\\s+4\\s+\\(_merge==4\\)")
  expect_manual_output_match(res, "nonmissing conflict\\s+5\\s+\\(_merge==5\\)")
  expect_manual_output_match(res, "1\\s+2\\s+1\\s+1\\s+11\\s+Missing updated \\(4\\)")
  expect_manual_output_match(res, "1\\s+3\\s+1\\s+1\\s+11\\s+Nonmissing conflict \\(5\\)")
  expect_manual_output_match(res, "2\\s+2\\s+\\.\\s+1\\s+12\\s+Nonmissing conflict \\(5\\)")
  expect_manual_output_match(res, "3\\s+4\\s+\\.\\s+\\.a\\s+14\\s+Missing updated \\(4\\)")
})

test_that("dmerge: manual example 8 keep(3 4 5) keeps only matched rows with update", {
  res <- run_manual_example(
    c(
      "use \"overlap1.dta\", clear",
      "merge m:1 id using \"overlap2.dta\", update keep(3 4 5)",
      "count"
    ),
    data = c("overlap1", "overlap2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Not matched\\s+0")
  expect_manual_output_match(res, "Matched\\s+14")
  expect_manual_output_match(res, "not updated\\s+5\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "missing updated\\s+4\\s+\\(_merge==4\\)")
  expect_manual_output_match(res, "nonmissing conflict\\s+5\\s+\\(_merge==5\\)")
  expect_manual_output_match(res, "^\\s*14\\s*$")
})

test_that("dmerge: manual example 9 performs the overlap2/overlap1 1:m merge in Stata row order", {
  res <- run_manual_example(
    c(
      "use \"overlap2.dta\", clear",
      "merge 1:m id using \"overlap1.dta\"",
      "list, sepby(id)"
    ),
    data = c("overlap2", "overlap1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Not matched\\s+2")
  expect_manual_output_match(res, "from master\\s+1\\s+\\(_merge==1\\)")
  expect_manual_output_match(res, "from using\\s+1\\s+\\(_merge==2\\)")
  expect_manual_output_match(res, "Matched\\s+14\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "1\\.\\s+1\\s+11\\s+1\\s+1\\s+1\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "2\\.\\s+2\\s+12\\s+\\.\\s+1\\s+1\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "3\\.\\s+3\\s+14\\s+\\.\\s+\\.a\\s+1\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "4\\.\\s+20\\s+18\\s+1\\s+1\\s+\\.\\s+Master only \\(1\\)")
  expect_manual_output_match(res, "5\\.\\s+1\\s+11\\s+1\\s+1\\s+2\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "6\\.\\s+1\\s+11\\s+1\\s+1\\s+3\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "7\\.\\s+1\\s+11\\s+1\\s+1\\s+4\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "8\\.\\s+2\\s+12\\s+\\.\\s+1\\s+2\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "12\\.\\s+2\\s+12\\s+\\.\\s+1\\s+6\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "13\\.\\s+3\\s+14\\s+\\.\\s+\\.a\\s+2\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "15\\.\\s+3\\s+14\\s+\\.\\s+\\.a\\s+4\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "16\\.\\s+10\\s+\\.\\s+5\\s+8\\s+1\\s+Using only \\(2\\)")
})

test_that("dmerge: sequential merge 1:1 _n matches by observation number", {
  res <- run_manual_example(
    c(
      "clear",
      "input x2",
      "7",
      "2",
      "1",
      "9",
      "3",
      "end",
      "save \"seq_using.dta\", replace",
      "clear",
      "input x1",
      "10",
      "30",
      "20",
      "5",
      "end",
      "merge 1:1 _n using \"seq_using.dta\"",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Not matched\\s+1")
  expect_manual_output_match(res, "from master\\s+0\\s+\\(_merge==1\\)")
  expect_manual_output_match(res, "from using\\s+1\\s+\\(_merge==2\\)")
  expect_manual_output_match(res, "Matched\\s+4\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "1\\.\\s+10\\s+7\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "2\\.\\s+30\\s+2\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "3\\.\\s+20\\s+1\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "4\\.\\s+5\\s+9\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "5\\.\\s+\\.\\s+3\\s+Using only \\(2\\)")

  res2 <- run_manual_example(
    c(
      "clear",
      "input x2",
      "7",
      "2",
      "end",
      "save \"seq_short.dta\", replace",
      "clear",
      "input x1",
      "10",
      "30",
      "20",
      "end",
      "merge 1:1 _n using \"seq_short.dta\"",
      "list"
    )
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res2$status, 0L, info = res2$output)
  expect_manual_output_match(res2, "from master\\s+1\\s+\\(_merge==1\\)")
  expect_manual_output_match(res2, "from using\\s+0\\s+\\(_merge==2\\)")
  expect_manual_output_match(res2, "Matched\\s+2\\s+\\(_merge==3\\)")
  expect_manual_output_match(res2, "3\\.\\s+20\\s+\\.\\s+Master only \\(1\\)")

  res3 <- run_manual_example(
    c(
      "clear",
      "input x2",
      "7",
      "2",
      "end",
      "save \"seq_eq.dta\", replace",
      "clear",
      "input x1",
      "10",
      "30",
      "end",
      "merge 1:1 _n using \"seq_eq.dta\", assert(match) nogenerate",
      "list"
    )
  )
  on.exit(unlink(res3$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res3$status, 0L, info = res3$output)
  expect_manual_output_match(res3, "Matched\\s+2")
  expect_manual_output_match(res3, "1\\.\\s+10\\s+7\\s*$")
  expect_manual_output_match(res3, "2\\.\\s+30\\s+2\\s*$")
})

test_that("dmerge: m:m merge pairs within key groups and repeats shorter group's last row", {
  res <- run_manual_example(
    c(
      "clear",
      "input id uv",
      "1 100",
      "1 200",
      "2 300",
      "2 400",
      "2 500",
      "4 600",
      "end",
      "save \"mm_using.dta\", replace",
      "clear",
      "input id mv",
      "1 10",
      "1 20",
      "1 30",
      "2 40",
      "2 50",
      "3 60",
      "end",
      "merge m:m id using \"mm_using.dta\"",
      "list"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Not matched\\s+2")
  expect_manual_output_match(res, "from master\\s+1\\s+\\(_merge==1\\)")
  expect_manual_output_match(res, "from using\\s+1\\s+\\(_merge==2\\)")
  expect_manual_output_match(res, "Matched\\s+6\\s+\\(_merge==3\\)")
  expect_manual_output_match(res, "1\\.\\s+1\\s+10\\s+100\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "2\\.\\s+1\\s+20\\s+200\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "3\\.\\s+1\\s+30\\s+200\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "4\\.\\s+2\\s+40\\s+300\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "5\\.\\s+2\\s+50\\s+400\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "6\\.\\s+3\\s+60\\s+\\.\\s+Master only \\(1\\)")
  expect_manual_output_match(res, "7\\.\\s+2\\s+50\\s+500\\s+Matched \\(3\\)")
  expect_manual_output_match(res, "8\\.\\s+4\\s+\\.\\s+600\\s+Using only \\(2\\)")
})

test_that("dmerge: R oracle confirms the autosize/autoexpense merge", {
  a <- manual_read_df("autosize")
  b <- manual_read_df("autoexpense")
  expect_equal(nrow(a), 6L)
  expect_equal(nrow(b), 5L)
  expect_equal(a$make[a$make == "Plym. Arrow"], "Plym. Arrow")
  m <- merge(a, b, by = "make", all = TRUE, sort = TRUE)
  expect_equal(nrow(m), 6L)
  expect_equal(sum(m$make == "Plym. Arrow" & is.na(m$price)), 1L)
  expect_equal(m$weight[m$make == "Toyota Celica"], 2410)
  expect_equal(m$price[m$make == "Toyota Celica"], 5899)
})
