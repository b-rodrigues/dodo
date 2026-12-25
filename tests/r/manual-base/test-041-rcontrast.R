# Stata 19 Base Reference Manual — contrast
# https://www.stata.com/manuals/rcontrast.pdf
#
# Representative examples from the one-way (cholesterol.dta) and two-way
# (bpchange.dta) models:
#   regress chol i.agegrp
#   margins agegrp
#   contrast agegrp
#   anova chol agegrp
#   contrast r.agegrp
#   contrast ar.agegrp
#   contrast p.agegrp, noeffects
#   contrast p(2 3 4).agegrp, noeffects
#   anova bpchange dose##gender
#   margins dose#gender
#   contrast r.gender@dose
#   contrast ar.dose@gender
#   contrast ar.dose#r.gender
#   contrast dose gender
#   contrast ar.dose r.gender

test_that("contrast: one-way and two-way manual examples", {
  res <- run_manual_example(
    c(
      'use "cholesterol.dta", clear',
      "label list ages",
      "regress chol i.agegrp",
      "margins agegrp",
      "contrast agegrp",
      "anova chol agegrp",
      "contrast r.agegrp",
      "contrast ar.agegrp",
      "contrast p.agegrp, noeffects",
      "contrast p(2 3 4).agegrp, noeffects",
      'use "bpchange.dta", clear',
      "label list gender",
      "anova bpchange dose##gender",
      "margins dose#gender",
      "contrast r.gender@dose",
      "contrast ar.dose@gender",
      "contrast ar.dose#r.gender",
      "contrast dose gender",
      "contrast ar.dose r.gender"
    ),
    data = c("cholesterol", "bpchange")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # One-way model: regress/anova and estimated cell means.
  # Note: cholesterol.dta stores Unicode en-dash (–) in ages value labels.
  expect_manual_output_match(res, "10(- |–)19\\s+180\\.5198\\s+2\\.666944\\s+67\\.69\\s+0\\.000")
  expect_manual_output_match(res, "20(- |–)29\\s+188\\.7233\\s+2\\.666944\\s+70\\.76\\s+0\\.000")
  expect_manual_output_match(res, "60(- |–)79\\s+219\\.282\\s+2\\.666944\\s+82\\.22\\s+0\\.000")
  expect_manual_output_match(res, "agegrp\\s+4\\s+35\\.02\\s+0\\.0000")
  expect_manual_output_match(res, "Denominator\\s+70")
  expect_manual_output_match(res, "agegrp\\s+14943\\.4\\s+4\\s+3735\\.8499\\s+35\\.02\\s+0\\.0000")

  # Reference-category contrasts.
  expect_manual_output_match(res, "\\(20(- |–)29 vs 10(- |–)19\\)\\s+1\\s+4\\.73\\s+0\\.0330")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 10(- |–)19\\)\\s+1\\s+32\\.62\\s+0\\.0000")
  expect_manual_output_match(res, "\\(40(- |–)59 vs 10(- |–)19\\)\\s+1\\s+63\\.91\\s+0\\.0000")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 10(- |–)19\\)\\s+1\\s+105\\.62\\s+0\\.0000")
  expect_manual_output_match(res, "\\(20(- |–)29 vs 10(- |–)19\\)\\s+8\\.203575\\s+3\\.771628\\s+\\.6812991\\s+15\\.72585")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 10(- |–)19\\)\\s+38\\.76221\\s+3\\.771628\\s+31\\.23993\\s+46\\.28448")

  # Reverse-adjacent contrasts.
  expect_manual_output_match(res, "\\(30(- |–)39 vs 20(- |–)29\\)\\s+1\\s+12\\.51\\s+0\\.0007")
  expect_manual_output_match(res, "\\(30(- |–)39 vs 20(- |–)29\\)\\s+13\\.33748\\s+3\\.771628\\s+5\\.815204\\s+20\\.85976")
  expect_manual_output_match(res, "\\(60(- |–)79 vs 40(- |–)59\\)\\s+8\\.611533\\s+3\\.771628\\s+1\\.089257\\s+16\\.13381")

  # Orthogonal polynomial contrasts.
  expect_manual_output_match(res, "\\(linear\\)\\s+1\\s+139\\.11\\s+0\\.0000")
  expect_manual_output_match(res, "\\(quadratic\\)\\s+1\\s+0\\.15\\s+0\\.6962")
  expect_manual_output_match(res, "\\(cubic\\)\\s+1\\s+0\\.37\\s+0\\.5448")
  expect_manual_output_match(res, "\\(quartic\\)\\s+1\\s+0\\.43\\s+0\\.5153")
  expect_manual_output_match(res, "Joint\\s+3\\s+0\\.32\\s+0\\.8129")

  # Two-way model: anova and interaction cell means.
  expect_manual_output_match(res, "dose\\s+963\\.48179\\s+2\\s+481\\.7409\\s+223\\.64\\s+0\\.0000")
  expect_manual_output_match(res, "gender\\s+355\\.11882\\s+1\\s+355\\.11882\\s+164\\.85\\s+0\\.0000")
  expect_manual_output_match(res, "dose#gender\\s+93\\.308093\\s+2\\s+46\\.654046\\s+21\\.66\\s+0\\.0000")
  expect_manual_output_match(res, "250#Male\\s+-7\\.35384\\s+\\.6563742\\s+-11\\.20\\s+0\\.000")
  expect_manual_output_match(res, "250#Female\\s+3\\.706567\\s+\\.6563742\\s+5\\.65\\s+0\\.000")
  expect_manual_output_match(res, "750#Female\\s+-14\\.38795\\s+\\.6563742\\s+-21\\.92\\s+0\\.000")

  # Simple effects of gender within dose.
  expect_manual_output_match(res, "\\(Female vs Male\\) 250\\s+1\\s+141\\.97\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\) 500\\s+1\\s+59\\.33\\s+0\\.0000")
  expect_manual_output_match(res, "\\(Female vs Male\\) 750\\s+1\\s+6\\.87\\s+0\\.0150")
  expect_manual_output_match(res, "\\(Female vs Male\\) 250\\s+11\\.06041\\s+\\.9282533\\s+9\\.144586\\s+12\\.97623")

  # Simple effects of dose within gender.
  expect_manual_output_match(res, "\\(500 vs 250\\) Male\\s+1\\s+47\\.24\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\) Female\\s+1\\s+122\\.90\\s+0\\.0000")
  expect_manual_output_match(res, "\\(750 vs 500\\) Male\\s+1\\s+11\\.06\\s+0\\.0028")
  expect_manual_output_match(res, "\\(750 vs 500\\) Female\\s+1\\s+70\\.68\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\) Male\\s+-6\\.380018\\s+\\.9282533\\s+-8\\.295839\\s+-4\\.464198")

  # Interaction contrasts.
  expect_manual_output_match(res, "\\(500 vs 250\\) \\(Female vs Male\\)\\s+1\\s+8\\.87\\s+0\\.0065")
  expect_manual_output_match(res, "\\(750 vs 500\\) \\(Female vs Male\\)\\s+1\\s+12\\.91\\s+0\\.0015")
  expect_manual_output_match(res, "\\(Female vs Male\\)\\s+-3\\.910716\\s+1\\.312748\\s+-6\\.620095\\s+-1\\.201336")

  # Main effects and decomposed main effects.
  expect_manual_output_match(res, "dose\\s+2\\s+223\\.64\\s+0\\.0000")
  expect_manual_output_match(res, "gender\\s+1\\s+164\\.85\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\)\\s+1\\s+161\\.27\\s+0\\.0000")
  expect_manual_output_match(res, "\\(750 vs 500\\)\\s+1\\s+68\\.83\\s+0\\.0000")
  expect_manual_output_match(res, "\\(500 vs 250\\)\\s+-8\\.335376\\s+\\.6563742\\s+-9\\.690066\\s+-6\\.980687")
  expect_manual_output_match(res, "\\(Female vs Male\\)\\s+6\\.881074\\s+\\.5359273\\s+5\\.774974\\s+7\\.987173")
})

test_that("contrast: R oracle reproduces manual one-way and two-way tests", {
  d <- haven::read_dta(manual_data_path("cholesterol"))
  y <- as.numeric(d$chol)
  g <- factor(as.numeric(d$agegrp))
  fit <- lm(y ~ g)
  a <- anova(fit)
  mse <- a$`Sum Sq`[2] / a$Df[2]
  expect_equal(a$`F value`[1], 35.02, tolerance = 5e-3)
  expect_equal(a$Df[2], 70)
  expect_equal(mse, 106.688853, tolerance = 5e-4)

  means <- as.numeric(tapply(y, g, mean))
  se <- sqrt(2 * mse / 15)
  expect_equal(means, c(180.5198, 188.7233, 202.0608, 210.6704, 219.282),
               tolerance = 5e-4)
  ref_diffs <- means[-1] - means[1]
  expect_equal(unname(ref_diffs), c(8.203575, 21.54105, 30.15067, 38.76221),
               tolerance = 5e-4)
  expect_equal(unname((ref_diffs / se)^2), c(4.730951, 32.62, 63.91, 105.62),
               tolerance = 5e-2)
  adj_diffs <- diff(means)
  expect_equal(unname(adj_diffs), c(8.203575, 13.33748, 8.60962, 8.611533),
               tolerance = 5e-4)
  expect_equal(unname((adj_diffs / se)^2), c(4.730951, 12.50517, 5.21087, 5.213185),
               tolerance = 5e-3)

  # Orthogonal polynomial decomposition on the five equally spaced groups.
  P <- contr.poly(5)[as.numeric(g), , drop = FALSE]
  pf <- lm(y ~ P[, 1] + P[, 2] + P[, 3] + P[, 4])
  pa <- anova(pf)
  f_poly <- pa$`F value`[1:4]
  expect_equal(unname(f_poly), c(139.11, 0.15, 0.37, 0.43), tolerance = 1e-2)
  ss_joint <- sum(pa$`Sum Sq`[2:4])
  f_joint <- (ss_joint / 3) / (pa$`Sum Sq`[5] / pa$Df[5])
  expect_equal(f_joint, 0.32, tolerance = 5e-3)
  expect_equal(pf(f_joint, 3, pa$Df[5], lower.tail = FALSE), 0.8129,
               tolerance = 5e-4)

  b <- haven::read_dta(manual_data_path("bpchange"))
  bfit <- lm(as.numeric(bpchange) ~ factor(dose) * factor(gender), data = b)
  ba <- anova(bfit)
  mse_b <- ba$`Sum Sq`[4] / ba$Df[4]
  expect_equal(ba$`F value`[1:3], c(223.64, 164.85, 21.66), tolerance = 5e-2)
  expect_equal(mse_b, 2.1541355, tolerance = 5e-5)

  cells <- tapply(as.numeric(b$bpchange), list(b$dose, b$gender), mean)
  expect_equal(unname(cells[, 1]), c(-7.35384, -13.73386, -16.82108),
               tolerance = 5e-4)
  expect_equal(unname(cells[, 2]), c(3.706567, -6.584167, -14.387951),
               tolerance = 5e-4)

  simple <- cells[, 2] - cells[, 1]
  se_simple <- sqrt(2 * mse_b / 5)
  expect_equal(unname(simple), c(11.06041, 7.149691, 2.433124), tolerance = 5e-4)
  expect_equal(unname((simple / se_simple)^2), c(141.9741, 59.32551, 6.870611),
               tolerance = 5e-2)

  dose_male <- diff(cells[, 1])
  dose_female <- diff(cells[, 2])
  expect_equal(unname(dose_male), c(-6.380018, -3.087217), tolerance = 5e-4)
  expect_equal(unname(dose_female), c(-10.29073, -7.803784), tolerance = 5e-4)
  expect_equal(unname((dose_male / se_simple)^2), c(47.2401, 11.06118),
               tolerance = 5e-2)
  expect_equal(unname((dose_female / se_simple)^2), c(122.9022, 70.67689),
               tolerance = 5e-2)

  int_diff <- diff(cells[, 2] - cells[, 1])
  se_int <- sqrt(4 * mse_b / 5)
  expect_equal(unname(int_diff), c(-3.910716, -4.716567), tolerance = 5e-4)
  expect_equal(unname((int_diff / se_int)^2), c(8.874614, 12.90889),
               tolerance = 5e-2)

  expect_equal(unname(diff(rowMeans(cells))), c(-8.335376, -5.4455),
               tolerance = 5e-4)
  expect_equal(unname(mean(cells[, 2]) - mean(cells[, 1])), 6.881074,
               tolerance = 5e-5)
  expect_equal(unname(diff(rowMeans(cells)) / sqrt(2 * mse_b / 10)),
               c(-12.69917, -8.29617), tolerance = 5e-3)
  expect_equal(unname((mean(cells[, 2]) - mean(cells[, 1])) /
                        sqrt(2 * mse_b / 15)), 12.83933, tolerance = 5e-3)
})
