# Stata 19 Base Reference Manual — intreg postestimation
# https://www.stata.com/manuals/rintregpostestimation.pdf
#
# Example 1 computes truncated expected wages above $5,000 and predictive
# probabilities over age:
#   intreg wage1 wage2 age c.age#c.age i.nev_mar i.rural school tenure
#   predict w1, e(5,.)
#   summarize w1
#   margins, predict(pr(5,.)) at(age=(20(5)50))

test_that("intreg postestimation: manual example 1 truncated predictions and margins", {
  res <- run_manual_example(
    c(
      'use "womenwage2.dta", clear',
      "intreg wage1 wage2 age c.age#c.age i.nev_mar i.rural school tenure",
      "predict w1, e(5,.)",
      "summarize w1",
      "margins, predict(pr(5,.)) at(age=(20(5)50))",
      "marginsplot"
    ),
    data = "womenwage2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "w1\\s+488\\s+18\\.02362\\s+4\\.583738\\s+8\\.717687\\s+35\\.31161")

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs = 488")
  expect_manual_output_match(res, "Model VCE: OIM")
  expect_manual_output_match(res, "Expression: Pr\\(y>5\\), predict\\(pr\\(5,\\.\\)\\)")
  expect_manual_output_match(res, "1\\._at: age = 20")
  expect_manual_output_match(res, "7\\._at: age = 50")
  expect_manual_output_match(res, "1\\s+\\.8912598\\s+\\.0151773\\s+58\\.72\\s+0\\.000\\s+\\.8615127\\s+\\.9210068")
  expect_manual_output_match(res, "2\\s+\\.9104568\\s+\\.0103467\\s+87\\.99\\s+0\\.000\\s+\\.8901775\\s+\\.930736")
  expect_manual_output_match(res, "3\\s+\\.9160005\\s+\\.0120025\\s+76\\.32\\s+0\\.000\\s+\\.892476\\s+\\.9395251")
  expect_manual_output_match(res, "4\\s+\\.9096667\\s+\\.0136693\\s+66\\.55\\s+0\\.000\\s+\\.8828753\\s+\\.9364581")
  expect_manual_output_match(res, "5\\s+\\.8894289\\s+\\.0206992\\s+42\\.97\\s+0\\.000\\s+\\.8488593\\s+\\.9299985")
  expect_manual_output_match(res, "6\\s+\\.8491103\\s+\\.0447429\\s+18\\.98\\s+0\\.000\\s+\\.7614159\\s+\\.9368048")
  expect_manual_output_match(res, "7\\s+\\.7781644\\s+\\.0970557\\s+8\\.02\\s+0\\.000\\s+\\.5879387\\s+\\.9683902")
})

test_that("intreg postestimation: R oracle reproduces truncated prediction summary", {
  d <- as.data.frame(haven::read_dta(manual_data_path("womenwage2")))
  b <- c(
    age = 0.7914438, age2 = -0.0132624, nev_mar = -0.2075022,
    rural = -3.043044, school = 1.334721, tenure = 0.8000664,
    cons = -12.70238
  )
  sigma <- 7.299626
  xb <- b["age"] * d$age + b["age2"] * d$age^2 + b["nev_mar"] * d$nev_mar +
    b["rural"] * d$rural + b["school"] * d$school + b["tenure"] * d$tenure +
    b["cons"]
  z <- (5 - xb) / sigma
  w1 <- xb + sigma * stats::dnorm(z) / (1 - stats::pnorm(z))
  expect_equal(mean(w1), 18.02362, tolerance = 5e-4)
  expect_equal(stats::sd(w1), 4.583738, tolerance = 5e-4)
  expect_equal(min(w1), 8.717687, tolerance = 5e-4)
  expect_equal(max(w1), 35.31161, tolerance = 5e-4)
})
