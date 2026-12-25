# Stata 19 Base Reference Manual — estimates for
# https://www.stata.com/manuals/restimatesfor.pdf
#
# Example 1 stores an OLS and a median regression of gpm = 1/mpg on auto.dta,
# then repeats the same interaction test across both stored models:
#   generate gpm = 1/mpg
#   regress gpm i.foreign i.foreign#c.weight displ
#   estimates store reg
#   qreg gpm i.foreign i.foreign#c.weight displ
#   estimates store qreg
#   estimates for reg qreg: test 0.foreign#c.weight==1.foreign#c.weight

test_that("estimates for: manual example 1 repeats a test across stored models", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate gpm = 1/mpg",
      "regress gpm i.foreign i.foreign#c.weight displ",
      "estimates store reg",
      "qreg gpm i.foreign i.foreign#c.weight displ",
      "estimates store qreg",
      "estimates for reg qreg: test 0.foreign#c.weight==1.foreign#c.weight"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Model reg")
  expect_manual_output_match(res, "Model qreg")
  expect_manual_output_match(res, "0b\\.foreign#c\\.weight - 1\\.foreign#c\\.weight = 0")
  expect_manual_output_match(res, "F\\(\\s+1,\\s+69\\)\\s+=\\s+4\\.87")
  expect_manual_output_match(res, "Prob > F\\s+=\\s+0\\.0307")
  expect_manual_output_match(res, "F\\(\\s+1,\\s+69\\)\\s+=\\s+0\\.03")
  expect_manual_output_match(res, "Prob > F\\s+=\\s+0\\.8554")
})

test_that("estimates for: R oracle reproduces the OLS interaction test", {
  a <- as.data.frame(manual_auto_df())
  a$gpm <- 1 / as.numeric(a$mpg)
  a$foreign <- as.numeric(a$foreign)
  a$weight <- as.numeric(a$weight)
  a$displ <- as.numeric(a$displacement)

  fit <- lm(gpm ~ foreign + I((1 - foreign) * weight) +
              I(foreign * weight) + displ, data = a)
  expect_equal(nobs(fit), 74)
  expect_equal(unname(coef(fit)),
               c(0.0053352, -0.0117756, 0.0000123, 0.00002, 0.0000296),
               tolerance = 5e-8)

  b <- coef(fit)
  V <- vcov(fit)
  L <- stats::setNames(rep(0, length(b)), names(b))
  L["I((1 - foreign) * weight)"] <- 1
  L["I(foreign * weight)"] <- -1
  f_stat <- as.numeric((L %*% b)^2 / (t(L) %*% V %*% L))
  expect_equal(f_stat, 4.87, tolerance = 5e-3)
  expect_equal(pf(f_stat, 1, 69, lower.tail = FALSE), 0.0307, tolerance = 5e-5)
})
