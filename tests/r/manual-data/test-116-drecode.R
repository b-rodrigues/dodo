# Stata 19 Data Management Reference Manual — drecode
# https://www.stata.com/manuals/drecode.pdf
#
#   use "recodexmpl.dta"
#   label list pparty
#   recode polpref (1 5 11 = 1 left) (2 3 = 2 center) (4 6/10 12 = 3 right), gen(polpref3)
#   tabulate polpref polpref3
#   recode age (0/9=1) (10/19=2) (20/29=3) (30/39=4) (40/49=5) (50/max=6), gen(iage)
#   generate iage = 1 + irecode(age,9,19,29,39,49)
#   generate iage = min(6, 1+int(age/10))
#   recode inc (min/10000 = 10000) (200000/max = 200000), gen(ninc)
#   generate ninc = inc
#   generate ninc = max(min(inc,200000),10000)
#   generate ninc = clip(inc,10000,200000)
#   recode x (.=9), gen(X)
#   generate X = cond(x==., 9, x)
#   mvencode x, mv(.=9) gen(X)
#   recode x (9=.a) (8=.), gen(z)
#   generate z = cond(x==9, .a, cond(x==8, ., x))
#   mvdecode x, mv(9=.a, 8=.) gen(z)
#   generate y = x
#   recode x (1=2) (2=1) (nonmissing=3) (missing=.), gen(z)
#   generate z = cond(x==1,2,cond(x==2,1,cond(!missing(x),3),.))
#   recode x (1=2) (2=1) (.=.) (nonmissing=3) (missing=.a), gen(z)

test_that("drecode: manual example output", {
  res <- run_manual_example(
    c(
      "use \"recodexmpl.dta\"",
      "label list pparty",
      "recode polpref (1 5 11 = 1 left) (2 3 = 2 center) (4 6/10 12 = 3 right), gen(polpref3)",
      "tabulate polpref polpref3",
      "recode age (0/9=1) (10/19=2) (20/29=3) (30/39=4) (40/49=5) (50/max=6), gen(iage)",
      "generate iage = 1 + irecode(age,9,19,29,39,49)",
      "generate iage = min(6, 1+int(age/10))",
      "recode inc (min/10000 = 10000) (200000/max = 200000), gen(ninc)",
      "generate ninc = inc",
      "generate ninc = max(min(inc,200000),10000)",
      "generate ninc = clip(inc,10000,200000)",
      "recode x (.=9), gen(X)",
      "generate X = cond(x==., 9, x)",
      "mvencode x, mv(.=9) gen(X)",
      "recode x (9=.a) (8=.), gen(z)",
      "generate z = cond(x==9, .a, cond(x==8, ., x))",
      "mvdecode x, mv(9=.a, 8=.) gen(z)",
      "generate y = x",
      "recode x (1=2) (2=1) (nonmissing=3) (missing=.), gen(z)",
      "generate z = cond(x==1,2,cond(x==2,1,cond(!missing(x),3),.))",
      "recode x (1=2) (2=1) (.=.) (nonmissing=3) (missing=.a), gen(z)"
    )
    , data = c("recodexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "pvda\\s+622\\s+0\\s+0\\s+622")
  expect_manual_output_match(res, "cda\\s+0\\s+525\\s+0\\s+525")
  expect_manual_output_match(res, "d66\\s+0\\s+634\\s+0\\s+634")
  expect_manual_output_match(res, "vvd\\s+0\\s+0\\s+930\\s+930")
})

test_that("drecode: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("recodexmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

