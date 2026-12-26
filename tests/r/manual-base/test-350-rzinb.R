# Stata 19 Base Reference Manual — zinb
# https://www.stata.com/manuals/rzinb.pdf
#
#   use "fish.dta"
#   zinb count persons livebait, inflate(child camper)
#   margins, dydx(child camper) predict(pr)

test_that("zinb: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fish.dta\"",
      "zinb count persons livebait, inflate(child camper)",
      "margins, dydx(child camper) predict(pr)"
    )
    , data = c("fish")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Zero-inflated\\s+negative\\s+binomial\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+250")
  expect_manual_output_match(res, "persons\\s+\\.9742984\\s+\\.1034938\\s+9\\.41\\s+0\\.000\\s+\\.7714543\\s+1\\.177142")
  expect_manual_output_match(res, "livebait\\s+1\\.557523\\s+\\.4124424\\s+3\\.78\\s+0\\.000\\s+\\.7491503\\s+2\\.365895")
  expect_manual_output_match(res, "_cons\\s+-2\\.730064\\s+\\.476953\\s+-5\\.72\\s+0\\.000\\s+-3\\.664874\\s+-1\\.795253")
})

