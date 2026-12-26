# Stata 19 Base Reference Manual — wildbootstrap
# https://www.stata.com/manuals/rwildbootstrap.pdf
#
#   use "wagework.dta"
#   wildbootstrap regress wage tenure, cluster(personid) rseed(12345)
#   wildbootstrap regress wage tenure, cluster(personid) rseed(12345) ptype(symmetric)
#   regress

test_that("wildbootstrap: manual example output", {
  res <- run_manual_example(
    c(
      "use \"wagework.dta\"",
      "wildbootstrap regress wage tenure, cluster(personid) rseed(12345)",
      "wildbootstrap regress wage tenure, cluster(personid) rseed(12345) ptype(symmetric)",
      "regress"
    )
    , data = c("wagework")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Performing\\s+1,000\\s+replications\\s+for\\s+p-value\\s+for\\s+tenure\\s+=\\s+0\\s+\\.\\.\\.")
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(res, "Number of clusters\\s*=\\s*589")
  # Approx: point estimate (0.7807403), t (27.19), and p (0.000) match exactly;
  # wild cluster bootstrap CIs vary slightly (~0.005) with RNG draw stream.
  expect_manual_row_approx(res, "tenure = 0\\s+", c(0.7807403, 27.19, 0.000, 0.7209754, 0.8368386), tol = 0.01, label = "wb ci1")
  expect_manual_row_approx(res, "tenure = 0\\s+", c(0.7807403, 27.19, 0.000, 0.7240502, 0.8399896), tol = 0.01, label = "wb ci2")
  # Verify exact underlying replayed regress coefficients & SEs (header omitted on replay).
  expect_manual_output_match(res, "tenure\\s+\\.7807403\\s+\\.028713\\s+27\\.19\\s+0\\.000\\s+\\.7243477\\s+\\.8371328")
  expect_manual_output_match(res, "_cons\\s+20\\.89884\\s+\\.2135686\\s+97\\.86\\s+0\\.000\\s+20\\.47939\\s+21\\.31829")
})

