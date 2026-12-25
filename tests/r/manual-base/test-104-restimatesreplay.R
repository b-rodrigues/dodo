# Stata 19 Base Reference Manual — estimates replay
# https://www.stata.com/manuals/restimatesreplay.pdf
#
# Example 1 stores an OLS and a median regression, repeats a test across both,
# and then replays the active (qreg) results followed by the stored reg model:
#   generate gpm = 1/mpg
#   regress gpm i.foreign i.foreign#c.weight displ
#   estimates store reg
#   qreg gpm i.foreign i.foreign#c.weight displ
#   estimates store qreg
#   estimates for reg qreg: test 0.foreign#c.weight==1.foreign#c.weight
#   estimates replay
#   estimates replay reg

test_that("estimates replay: manual example 1 redisplays active and stored models", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate gpm = 1/mpg",
      "regress gpm i.foreign i.foreign#c.weight displ",
      "estimates store reg",
      "qreg gpm i.foreign i.foreign#c.weight displ",
      "estimates store qreg",
      "estimates for reg qreg: test 0.foreign#c.weight==1.foreign#c.weight",
      "estimates replay",
      'display "ACTIVE_CMD=" e(cmd)',
      "estimates replay reg",
      'display "AFTER_REPLAY_CMD=" e(cmd)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Active estimates are the median regression (qreg).
  expect_manual_output_match(res, "Model qreg")
  expect_manual_output_match(res, "Median regression\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "Min sum of deviations .1600739\\s+Pseudo R2\\s*=\\s*0\\.5763")
  expect_manual_output_match(res, "Foreign\\s+\\.0065352\\s+\\.0109777\\s+0\\.60\\s+0\\.554\\s+-\\s*\\.0153647\\s+\\.0284351")
  expect_manual_output_match(res, "Domestic\\s+\\.0000147\\s+2\\.93e-06\\s+5\\.00\\s+0\\.000\\s+8\\.81e-06\\s+\\.0000205")
  expect_manual_output_match(res, "Foreign\\s+\\.0000155\\s+4\\.17e-06\\s+3\\.71\\s+0\\.000\\s+7\\.16e-06\\s+\\.0000238")
  expect_manual_output_match(res, "displacement\\s+\\.0000179\\s+\\.0000239\\s+0\\.75\\s+0\\.457\\s+-\\s*\\.0000298\\s+\\.0000656")
  expect_manual_output_match(res, "_cons\\s+\\.0003134\\s+\\.0059612\\s+0\\.05\\s+0\\.958\\s+-\\s*\\.0115789\\s+\\.0122056")

  # estimates replay reg redisplays the stored OLS estimates.
  expect_manual_output_match(res, "Model reg")
  expect_manual_output_match(res, "Source\\s+SS\\s+df\\s+MS\\s+Number of obs\\s*=\\s*74")
  expect_manual_output_match(res, "F\\(4, 69\\)\\s*=\\s*61\\.62")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.7813")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.7686")
  expect_manual_output_match(res, "Foreign\\s+-\\s*\\.0117756\\s+\\.0086088\\s+-1\\.37\\s+0\\.176\\s+-\\s*\\.0289497\\s+\\.0053986")
  expect_manual_output_match(res, "Domestic\\s+\\.0000123\\s+2\\.30e-06\\s+5\\.36\\s+0\\.000\\s+7\\.75e-06\\s+\\.0000169")
  expect_manual_output_match(res, "Foreign\\s+\\.00002\\s+3\\.27e-06\\s+6\\.12\\s+0\\.000\\s+\\.0000135\\s+\\.0000265")
  expect_manual_output_match(res, "displacement\\s+\\.0000296\\s+\\.0000187\\s+1\\.58\\s+0\\.119\\s+-7\\.81e-06\\s+\\.000067")
  expect_manual_output_match(res, "_cons\\s+\\.0053352\\s+\\.0046748\\s+1\\.14\\s+0\\.258\\s+-\\s*\\.0039909\\s+\\.0146612")

  # Replaying a named model leaves the active estimates as qreg.
  expect_identical(manual_tag(res, "ACTIVE_CMD"), "qreg")
  expect_identical(manual_tag(res, "AFTER_REPLAY_CMD"), "qreg")
})

test_that("estimates replay: R oracle confirms the replayed OLS coefficients", {
  a <- as.data.frame(manual_auto_df())
  a$gpm <- 1 / as.numeric(a$mpg)
  a$foreign <- as.numeric(a$foreign)
  a$weight <- as.numeric(a$weight)
  a$displ <- as.numeric(a$displacement)
  fit <- lm(gpm ~ foreign + I((1 - foreign) * weight) +
              I(foreign * weight) + displ, data = a)

  expect_equal(unname(coef(fit)),
               c(0.0053352, -0.0117756, 0.0000123, 0.00002, 0.0000296),
               tolerance = 5e-8)
  expect_equal(summary(fit)$r.squared, 0.7813, tolerance = 5e-4)
  expect_equal(summary(fit)$adj.r.squared, 0.7686, tolerance = 5e-4)
})
