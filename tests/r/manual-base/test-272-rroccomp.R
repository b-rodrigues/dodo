# Stata 19 Base Reference Manual — roccomp
# https://www.stata.com/manuals/rroccomp.pdf
#
#   use "ct.dta"
#   list in 1/7, sep(0)
#   roccomp status mod1 mod2, graph summary
#   use "ct2.dta"
#   roccomp status mod1 mod2 mod3, graph summary
#   roccomp status mod1 mod3
#   matrix C=(1,0,-1)
#   roccomp status mod1 mod2 mod3, test(C)
#   matrix C=(1,-.5,-.5)
#   roccomp status mod1 mod2 mod3, test(C)
#   matrix C=(-1,0,1 \ 0,-1,1)
#   mat list C

test_that("roccomp: manual example output", {
  res <- run_manual_example(
    c(
      "use \"ct.dta\"",
      "list in 1/7, sep(0)",
      "roccomp status mod1 mod2, graph summary",
      "use \"ct2.dta\"",
      "roccomp status mod1 mod2 mod3, graph summary",
      "roccomp status mod1 mod3",
      "matrix C=(1,0,-1)",
      "roccomp status mod1 mod2 mod3, test(C)",
      "matrix C=(1,-.5,-.5)",
      "roccomp status mod1 mod2 mod3, test(C)",
      "matrix C=(-1,0,1 \\ 0,-1,1)",
      "mat list C"
    )
    , data = c("ct", "ct2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mod1\\s+112\\s+0\\.8828\\s+0\\.0317\\s+0\\.82067\\s+0\\.94498")
  expect_manual_output_match(res, "mod2\\s+112\\s+0\\.9302\\s+0\\.0256\\s+0\\.88005\\s+0\\.98042")
  expect_manual_output_match(res, "mod3\\s+112\\s+0\\.9240\\s+0\\.0241\\s+0\\.87670\\s+0\\.97132")
  expect_manual_output_match(res, "mod1\\s+112\\s+0\\.8828\\s+0\\.0317\\s+0\\.82067\\s+0\\.94498")
})

test_that("roccomp: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("ct")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

