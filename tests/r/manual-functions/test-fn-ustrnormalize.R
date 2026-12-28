# Stata 19 Functions Reference Manual - ustrnormalize(s,norm)
test_that("fn ustrnormalize: Unicode normalization", {
  res <- run_manual_example(c(
    "display \"RESULT=[\" + ustrnormalize(\"i\" + uchar(776), \"nfc\") + \"]\""
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_fn_string(res, stringi::stri_trans_nfc(intToUtf8(c(0x69, 0x308))))
})

