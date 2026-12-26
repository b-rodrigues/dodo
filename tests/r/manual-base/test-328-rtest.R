# Stata 19 Base Reference Manual — test
# https://www.stata.com/manuals/rtest.pdf
#
#   use "census3.dta"
#   regress brate medage c.medage#c.medage i.region
#   test 3.region=0

test_that("test: manual example output", {
  res <- run_manual_example(
    c(
      "use \"census3.dta\"",
      "regress brate medage c.medage#c.medage i.region",
      "test 3.region=0"
    )
    , data = c("census3")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+38803\\.4208\\s+5\\s+7760\\.68416\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+3393\\.39921\\s+44\\s+77\\.1227094\\s+R-squared\\s+=\\s+0\\.9196")
  expect_manual_output_match(res, "medage\\s+-109\\.0958\\s+13\\.52452\\s+-8\\.07\\s+0\\.000\\s+-136\\.3527\\s+-81\\.83892")
  expect_manual_output_match(res, "c\\.medage\\s+1\\.635209\\s+\\.2290536\\s+7\\.14\\s+0\\.000\\s+1\\.173582\\s+2\\.096836")
  expect_manual_output_match(res, "South\\s+7\\.366445\\s+3\\.953335\\s+1\\.86\\s+0\\.069")
  expect_manual_output_match(res, "West\\s+21\\.39679\\s+4\\.650601\\s+4\\.60\\s+0\\.000")
  expect_manual_output_match(res, "_cons\\s+1947\\.611\\s+199\\.8405\\s+9\\.75\\s+0\\.000")
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+3\\.region\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*44\\)\\s*=\\s*3\\.47")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0691")
})

