# Stata 19 Base Reference Manual — stepwise
# https://www.stata.com/manuals/rstepwise.pdf
#
#   use "auto.dta", clear
#   stepwise, pr(.2): regress mpg c.weight##c.weight displ gear turn headroom i.foreign price
#   stepwise, pr(.2): regress mpg c.weight##c.weight (displ gear) turn headroom i.foreign price

test_that("stepwise: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "stepwise, pr(.2): regress mpg c.weight##c.weight displ gear turn headroom i.foreign price",
      "stepwise, pr(.2): regress mpg c.weight##c.weight (displ gear) turn headroom i.foreign price"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "p\\s*=\\s*0\\.7116\\s*>=\\s*0\\.2000,\\s*removing\\s+headroom")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.6138\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.3278\\s*>=\\s*0\\.2000,\\s*removing\\s+price")
  expect_manual_output_match(res, "Model\\s+1736\\.31455\\s+5\\s+347\\.262911\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+707\\.144906\\s+68\\s+10\\.3991898\\s+R-squared\\s+=\\s+0\\.7106")
  expect_manual_output_match(res, "weight\\s+-\\.0158002\\s+\\.0039169\\s+-4\\.03\\s+0\\.000\\s+-\\.0236162\\s+-\\.0079842")
  expect_manual_output_match(res, "c\\.weight\\s+1\\.77e-06\\s+6\\.20e-07\\s+2\\.86\\s+0\\.006\\s+5\\.37e-07\\s+3\\.01e-06")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.3944\\s*>=\\s*0\\.2000,\\s*removing\\s+displacement\\s+gear_ratio")
  expect_manual_output_match(res, "p\\s*=\\s*0\\.2798\\s*>=\\s*0\\.2000,\\s*removing\\s+price")
  expect_manual_output_match(res, "Model\\s+1716\\.80842\\s+4\\s+429\\.202105\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "weight\\s+-\\.0160341\\s+\\.0039379\\s+-4\\.07\\s+0\\.000\\s+-\\.0238901\\s+-\\.0081782")
})
