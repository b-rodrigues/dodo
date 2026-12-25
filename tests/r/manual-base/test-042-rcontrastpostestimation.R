# Stata 19 Base Reference Manual — contrast postestimation
# https://www.stata.com/manuals/rcontrastpostestimation.pdf
#
# The worked example fits an anova on cholesterol.dta, posts polynomial
# contrasts, and then tests the quadratic, cubic, and quartic terms jointly:
#   anova chol agegrp
#   contrast p.agegrp, noeffects post
#   test p2.agegrp p3.agegrp p4.agegrp

test_that("contrast postestimation: manual example posts polynomial contrasts", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "anova chol agegrp",
      "contrast p.agegrp, noeffects post",
      "test p2.agegrp p3.agegrp p4.agegrp"
    ),
    data = "cholesterol"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "\\(linear\\)\\s+1\\s+139\\.11\\s+0\\.0000")
  expect_manual_output_match(res, "\\(quadratic\\)\\s+1\\s+0\\.15\\s+0\\.6962")
  expect_manual_output_match(res, "\\(cubic\\)\\s+1\\s+0\\.37\\s+0\\.5448")
  expect_manual_output_match(res, "\\(quartic\\)\\s+1\\s+0\\.43\\s+0\\.5153")
  expect_manual_output_match(res, "Joint\\s+4\\s+35\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "Denominator\\s+70")
  expect_manual_output_match(res, "\\( 1\\)\\s+p2\\.agegrp = 0")
  expect_manual_output_match(res, "\\( 2\\)\\s+p3\\.agegrp = 0")
  expect_manual_output_match(res, "\\( 3\\)\\s+p4\\.agegrp = 0")
  expect_manual_output_match(res, "F\\(\\s*3,\\s*70\\)\\s*=\\s*0\\.32")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.8129")
})

test_that("contrast postestimation: R oracle reproduces posted polynomial tests", {
  d <- haven::read_dta(manual_data_path("cholesterol"))
  y <- as.numeric(d$chol)
  g <- as.numeric(d$agegrp)
  P <- contr.poly(5)[g, , drop = FALSE]
  fit <- lm(y ~ P[, 1] + P[, 2] + P[, 3] + P[, 4])
  a <- anova(fit)

  expect_equal(unname(a$`F value`[1:4]), c(139.11, 0.15, 0.37, 0.43),
               tolerance = 1e-2)
  expect_equal(a$Df[5], 70)

  ss_joint <- sum(a$`Sum Sq`[2:4])
  f_joint <- (ss_joint / 3) / (a$`Sum Sq`[5] / a$Df[5])
  expect_equal(f_joint, 0.32, tolerance = 5e-3)
  expect_equal(pf(f_joint, 3, 70, lower.tail = FALSE), 0.8129,
               tolerance = 5e-4)

  # The full-model joint test matches the one-way agegrp test.
  fit_full <- lm(y ~ factor(g))
  expect_equal(unname(anova(fit_full)$`F value`[1]), 35.02,
               tolerance = 5e-3)
})
