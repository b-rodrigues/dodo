# Stata 19 Base Reference Manual — predictnl
# https://www.stata.com/manuals/rpredictnl.pdf
#
#   use "lbw.dta"
#   probit low lwt smoke ptl ht
#   predictnl phat = normal(_b[_cons] + _b[ht]*ht + _b[ptl]*ptl + _b[smoke]*smoke + _b[lwt]*lwt), se(phat_se)
#   list phat phat_se lwt smoke ptl ht in -10/l
#   drop phat phat_se
#   predictnl phat = norm(xb()), se(phat_se)
#   list phat phat_se lwt smoke ptl ht in -10/l

test_that("predictnl: manual example output", {
  res <- run_manual_example(
    c(
      "use \"lbw.dta\"",
      "probit low lwt smoke ptl ht",
      "predictnl phat = normal(_b[_cons] + _b[ht]*ht + _b[ptl]*ptl + _b[smoke]*smoke + _b[lwt]*lwt), se(phat_se)",
      "list phat phat_se lwt smoke ptl ht in -10/l",
      "drop phat phat_se",
      "predictnl phat = norm(xb()), se(phat_se)",
      "list phat phat_se lwt smoke ptl ht in -10/l"
    )
    , data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Probit\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+189")
  expect_manual_output_match(res, "lwt\\s+-\\.0095164\\s+\\.0036875\\s+-2\\.58\\s+0\\.010\\s+-\\.0167438\\s+-\\.0022891")
  expect_manual_output_match(res, "smoke\\s+\\.3487004\\s+\\.2041772\\s+1\\.71\\s+0\\.088\\s+-\\.0514794\\s+\\.7488803")
  expect_manual_output_match(res, "ptl\\s+\\.365667\\s+\\.1921201\\s+1\\.90\\s+0\\.057\\s+-\\.0108815\\s+\\.7422154")
})

test_that("predictnl: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("lbw")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 189L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

