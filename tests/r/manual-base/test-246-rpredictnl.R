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
  expect_manual_output_match(res, "180\\.\\s+\\.2363556\\s+\\.042707\\s+120\\s+Nonsmoker\\s+0\\s+0")
  expect_manual_output_match(res, "181\\.\\s+\\.6577712\\s+\\.1580714\\s+154\\s+Nonsmoker\\s+1\\s+1")
  expect_manual_output_match(res, "185\\.\\s+\\.4477045\\s+\\.079889\\s+95\\s+Smoker\\s+0\\s+0")
  expect_manual_output_match(res, "189\\.\\s+\\.7316517\\s+\\.1361469\\s+130\\s+Smoker\\s+0\\s+1")
  expect_true(
    sum(grepl("^\\s*180\\.\\s+\\.2363556\\s+\\.042707\\s+120\\s+Nonsmoker\\s+0\\s+0", res$lines)) >= 2L,
    info = paste("Expected both predictnl calls to list row 180\n", res$output)
  )
})

