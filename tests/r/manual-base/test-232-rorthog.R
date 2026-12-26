# Stata 19 Base Reference Manual — orthog
# https://www.stata.com/manuals/rorthog.pdf
#
#   use "auto.dta"
#   correlate length weight headroom trunk
#   regress price length weight headroom trunk
#   orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)
#   regress price olength oweight oheadroom otrunk
#   matrix b = e(b)*inv(R)'
#   matrix list b

test_that("orthog: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "correlate length weight headroom trunk",
      "regress price length weight headroom trunk",
      "orthog length weight headroom trunk, gen(olength oweight oheadroom otrunk) matrix(R)",
      "regress price olength oweight oheadroom otrunk",
      "matrix b = e(b)*inv(R)'",
      "matrix list b"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "olength\\s+1265\\.049\\s+279\\.5584\\s+4\\.53\\s+0\\.000\\s+707\\.3454\\s+1822\\.753")
  expect_manual_output_match(res, "oweight\\s+1175\\.765\\s+279\\.5584\\s+4\\.21\\s+0\\.000\\s+618\\.0617\\s+1733\\.469")
  expect_manual_output_match(res, "oheadroom\\s+-349\\.9916\\s+279\\.5584\\s+-1\\.25\\s+0\\.215\\s+-907\\.6955\\s+207\\.7122")
  expect_manual_output_match(res, "otrunk\\s+290\\.0776\\s+279\\.5584\\s+1\\.04\\s+0\\.303\\s+-267\\.6262\\s+847\\.7815")
  expect_manual_output_match(res, "_cons\\s+6165\\.257\\s+279\\.5584\\s+22\\.05\\s+0\\.000\\s+5607\\.553\\s+6722\\.961")
  expect_manual_output_match(res, "b\\[1,5\\]")
  expect_manual_output_match(res, "y1\\s+-101\\.70924\\s+4\\.7530659\\s+-711\\.56789\\s+114\\.08591\\s+11488\\.475")
})

