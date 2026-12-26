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
  expect_manual_output_match(res, "Wild\\s+cluster\\s+bootstrap\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
  expect_manual_output_match(res, "Linear\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+1,928")
})

