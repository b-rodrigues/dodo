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
  expect_manual_output_match(res, "tenure = 0\\s+\\.7807403\\s+27\\.19\\s+0\\.000\\s+\\.7209754\\s+\\.8368386")
  expect_manual_output_match(res, "tenure = 0\\s+\\.7807403\\s+27\\.19\\s+0\\.000\\s+\\.7240502\\s+\\.8399896")
  expect_manual_output_match(res, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(res, "F\\(1,\\s*588\\)\\s*=\\s*739\\.36")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.4212")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.5097")
  expect_manual_output_match(res, "tenure\\s+\\.7807403\\s+\\.028713\\s+27\\.19\\s+0\\.000\\s+\\.7243477\\s+\\.8371328")
  expect_manual_output_match(res, "_cons\\s+20\\.89884\\s+\\.2135686\\s+97\\.86\\s+0\\.000\\s+20\\.47939\\s+21\\.31829")
})

