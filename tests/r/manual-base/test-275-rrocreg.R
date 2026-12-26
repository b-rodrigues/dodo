# Stata 19 Base Reference Manual — rocreg
# https://www.stata.com/manuals/rrocreg.pdf
#
#   use "hanley.dta"
#   list disease rating in 1/9
#   roctab disease rating, graph aspectratio(1) name(a) nodraw title("roctab")
#   quietly rocreg disease rating
#   rocregplot, name(b) nodraw legend(off) title("rocreg")
#   graph combine a b
#   roctab disease rating, summary
#   rocreg disease rating, tiecorrected bseed(29092)

test_that("rocreg: manual example output", {
  res <- run_manual_example(
    c(
      "use \"hanley.dta\"",
      "list disease rating in 1/9",
      "roctab disease rating, graph aspectratio(1) name(a) nodraw title(\"roctab\")",
      "quietly rocreg disease rating",
      "rocregplot, name(b) nodraw legend(off) title(\"rocreg\")",
      "graph combine a b",
      "roctab disease rating, summary",
      "rocreg disease rating, tiecorrected bseed(29092)"
    )
    , data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bootstrap\\s+results\\s+Number\\s+of\\s+obs\\s+=\\s+109")
})

test_that("rocreg: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hanley")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 109L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

