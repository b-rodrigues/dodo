# Stata 19 Base Reference Manual — estat summarize
# https://www.stata.com/manuals/restatsummarize.pdf
#
# Example 1 summarizes the mlogit model variables on sysdsn1.dta; Example 2
# uses reg3 on supDem.dta and the equation option.

test_that("estat summarize: manual examples 1-2 estimation-sample summaries", {
  res <- run_manual_example(
    c(
      'use "sysdsn1.dta", clear',
      "mlogit insure age male nonwhite i.site",
      "estat summarize, noomitted",
      'use "supDem.dta", clear',
      "reg3 (Demand:quantity price pcompete income) (Supply:quantity price praw), endog(price)",
      "estat summarize, equation"
    ),
    data = c("sysdsn1", "supDem")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Estimation sample mlogit\\s+Number of obs\\s*=\\s*615")
  expect_manual_output_match(res, "Variable\\s+Mean\\s+Std\\. dev\\.\\s+Min\\s+Max")
  expect_manual_output_match(res, "insure\\s+1\\.596748\\s+\\.6225846\\s+1\\s+3")
  expect_manual_output_match(res, "age\\s+44\\.46832\\s+14\\.18523\\s+18\\.11087\\s+86\\.07254")
  expect_manual_output_match(res, "male\\s+\\.2504065\\s+\\.4335998\\s+0\\s+1")
  expect_manual_output_match(res, "nonwhite\\s+\\.196748\\s+\\.3978638\\s+0\\s+1")
  expect_manual_output_match(res, "2\\s+\\.3707317\\s+\\.4833939\\s+0\\s+1")
  expect_manual_output_match(res, "3\\s+\\.3138211\\s+\\.4644224\\s+0\\s+1")

  expect_manual_output_match(res, "Estimation sample reg3\\s+Number of obs\\s*=\\s*49")
  expect_manual_output_match(res, "quantity\\s+12\\.61818\\s+2\\.774952\\s+7\\.710694\\s+20\\.04767")
  expect_manual_output_match(res, "price\\s+32\\.70944\\s+2\\.882684\\s+26\\.38185\\s+38\\.47692")
  expect_manual_output_match(res, "pcompete\\s+5\\.929975\\s+3\\.508264\\s+\\.2076465\\s+11\\.55491")
  expect_manual_output_match(res, "income\\s+7\\.811735\\s+4\\.18859\\s+\\.5704173\\s+14\\.00767")
  expect_manual_output_match(res, "praw\\s+4\\.740891\\s+2\\.962565\\s+\\.1510276\\s+9\\.79881")
})

test_that("estat summarize: R oracle recomputes the estimation-sample statistics", {
  d <- as.data.frame(haven::read_dta(manual_data_path("sysdsn1")))
  d <- d[complete.cases(d[, c("insure", "age", "male", "nonwhite", "site")]), ]
  expect_equal(nrow(d), 615)
  stats4 <- function(x) c(mean(x), sd(x), min(x), max(x))

  expect_equal(stats4(as.numeric(d$insure)),
               c(1.596748, 0.6225846, 1, 3), tolerance = 5e-7)
  expect_equal(stats4(d$age),
               c(44.46832, 14.18523, 18.11087, 86.07254), tolerance = 5e-5)
  expect_equal(stats4(d$male),
               c(0.2504065, 0.4335998, 0, 1), tolerance = 5e-7)
  expect_equal(stats4(d$nonwhite),
               c(0.196748, 0.3978638, 0, 1), tolerance = 5e-7)
  expect_equal(stats4(as.numeric(d$site == 2)),
               c(0.3707317, 0.4833939, 0, 1), tolerance = 5e-7)
  expect_equal(stats4(as.numeric(d$site == 3)),
               c(0.3138211, 0.4644224, 0, 1), tolerance = 5e-7)

  s <- as.data.frame(haven::read_dta(manual_data_path("supDem")))
  expect_equal(nrow(s), 49)
  expect_equal(stats4(s$quantity),
               c(12.61818, 2.774952, 7.710694, 20.04767), tolerance = 5e-5)
  expect_equal(stats4(s$price),
               c(32.70944, 2.882684, 26.38185, 38.47692), tolerance = 5e-5)
  expect_equal(stats4(s$pcompete),
               c(5.929975, 3.508264, 0.2076465, 11.55491), tolerance = 5e-5)
  expect_equal(stats4(s$income),
               c(7.811735, 4.18859, 0.5704173, 14.00767), tolerance = 5e-5)
  expect_equal(stats4(s$praw),
               c(4.740891, 2.962565, 0.1510276, 9.79881), tolerance = 5e-5)
})
