# Manual entry: [LASSO] Lasso inference intro — Introduction to inferential lasso models
# URL: https://www.stata.com/manuals/lassolassoinferenceintro.pdf

test_that("Lasso inference intro: compare dsregress, poregress, and xporegress on common DGP", {
  # Mirrors the conceptual workflow comparing lasso (no SEs), dsregress, poregress, and xporegress
  # using the manual's syntax patterns on breathe.dta.
  code <- '
use breathe.dta, clear
do no2
dsregress react no2_class, controls($cc i.($fc))
display "DS_CMD=" e(cmd)
display "DS_N=" e(N)
display "DS_P=" e(k_controls)
display "DS_B=" %12.7f _b[no2_class]
display "DS_SE=" %12.7f _se[no2_class]

poregress react no2_class, controls($cc i.($fc))
display "PO_CMD=" e(cmd)
display "PO_N=" e(N)
display "PO_P=" e(k_controls)
display "PO_B=" %12.7f _b[no2_class]
display "PO_SE=" %12.7f _se[no2_class]

xporegress react no2_class, controls($cc i.($fc)) rseed(12345)
display "XPO_CMD=" e(cmd)
display "XPO_N=" e(N)
display "XPO_P=" e(k_controls)
display "XPO_KF=" e(n_xfolds)
display "XPO_B=" %12.7f _b[no2_class]
display "XPO_SE=" %12.7f _se[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "DS_CMD"), "dsregress")
  expect_equal(manual_tag(res, "PO_CMD"), "poregress")
  expect_equal(manual_tag(res, "XPO_CMD"), "xporegress")

  # All three share estimation sample N = 1036 and 32 controls (per Inference examples).
  expect_equal(manual_num(res, "DS_N"), 1036)
  expect_equal(manual_num(res, "PO_N"), 1036)
  expect_equal(manual_num(res, "XPO_N"), 1036)
  expect_equal(manual_num(res, "DS_P"), 32)
  expect_equal(manual_num(res, "PO_P"), 32)
  expect_equal(manual_num(res, "XPO_P"), 32)
  expect_equal(manual_num(res, "XPO_KF"), 10)

  # Positive nitrogen-dioxide effect around 2.2-2.6 in all three estimators
  for (pfx in c("DS", "PO", "XPO")) {
    b <- manual_num(res, paste0(pfx, "_B"))
    se <- manual_num(res, paste0(pfx, "_SE"))
    expect_true(is.finite(b) && b > 1.5 && b < 3.5, info = paste(pfx, "b =", b))
    expect_true(is.finite(se) && se > 0.2 && se < 1.5, info = paste(pfx, "se =", se))
  }
})
