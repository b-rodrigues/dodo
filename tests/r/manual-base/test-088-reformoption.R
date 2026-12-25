# Stata 19 Base Reference Manual — eform option
# https://www.stata.com/manuals/reform_option.pdf
#
# Example 1 fits a survey-weighted logit on nhanes2d.dta and displays odds
# ratios with svy, or:. The dataset carries its own svyset metadata
# (finalwgt, strata, psu). The equivalent suffix form is also shown:
#   use https://www.stata-press.com/data/r19/nhanes2d
#   svy, or: logit highbp female black
#   svy: logit highbp female black, or

test_that("eform option: manual example 1 svy logit odds ratios", {
  res <- run_manual_example(
    c(
      'use "nhanes2d.dta", clear',
      "svy, or: logit highbp female black",
      "svy: logit highbp female black, or"
    ),
    data = "nhanes2d"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "highbp\\s+Odds ratio")
  female_row <- "female\\s+\\.6107011\\s+\\.0326159\\s+-9\\.23\\s+0\\.000\\s+\\.5476753\\s+\\.6809798"
  black_row <- "black\\s+1\\.384865\\s+\\.1336054\\s+3\\.37\\s+0\\.002\\s+1\\.137507\\s+1\\.686011"
  cons_row <- "_cons\\s+\\.7249332\\s+\\.0551062\\s+-4\\.23\\s+0\\.000\\s+\\.6208222\\s+\\.8465035"
  expect_manual_output_match(res, female_row)
  expect_manual_output_match(res, black_row)
  expect_manual_output_match(res, cons_row)
  expect_manual_output_match(res, "Note: _cons estimates baseline odds\\.")
  # Both the prefix form and suffix form print the same exponentiated table.
  expect_gte(sum(grepl(female_row, res$lines, perl = TRUE)), 2L)
})

test_that("eform option: R oracle reproduces survey logit ORs and linearized SEs", {
  d <- haven::read_dta(manual_data_path("nhanes2d"))
  expect_equal(nrow(d), 10351)
  expect_true(all(c("highbp", "female", "black", "finalwgt", "strata", "psu") %in% names(d)))

  # Pweights are scale invariant for point estimates; normalize for glm().
  w <- as.numeric(d$finalwgt) / mean(as.numeric(d$finalwgt))
  fit <- suppressWarnings(
    glm(highbp ~ female + black, data = d, family = binomial(), weights = w)
  )
  b <- coef(fit)
  X <- model.matrix(~ female + black, data = d)
  p <- fitted(fit)
  A <- crossprod(X * (w * p * (1 - p)), X)
  score <- X * (w * (as.numeric(d$highbp) - p))

  # Linearized variance for a stratified, with-replacement PSU design.
  B <- matrix(0, nrow = ncol(X), ncol = ncol(X))
  design_df <- 0
  for (h in unique(as.integer(d$strata))) {
    idx <- which(as.integer(d$strata) == h)
    psu_totals <- lapply(unique(as.integer(d$psu[idx])), function(psu) {
      colSums(score[idx[as.integer(d$psu[idx]) == psu], , drop = FALSE])
    })
    M <- do.call(rbind, psu_totals)
    nh <- nrow(M)
    if (nh > 1) {
      B <- B + (nh / (nh - 1)) * cov(M) * (nh - 1)
      design_df <- design_df + nh - 1
    }
  }
  V <- solve(A) %*% B %*% solve(A)
  se_beta <- sqrt(diag(V))
  OR <- exp(b)
  se_OR <- OR * se_beta
  t_stat <- b / se_beta

  expect_equal(unname(OR), c(0.7249332, 0.6107011, 1.3848645),
               tolerance = 2e-6)
  expect_equal(unname(se_OR), c(0.0551062, 0.0326159, 0.1336054),
               tolerance = 5e-7)
  expect_equal(unname(t_stat), c(-4.231708, -9.233700, 3.374976),
               tolerance = 1e-3)

  expect_equal(design_df, 31)
  t_crit <- qt(0.975, design_df)
  ci_lo <- exp(b - t_crit * se_beta)
  ci_hi <- exp(b + t_crit * se_beta)
  expect_equal(unname(ci_lo), c(0.6208222, 0.5476753, 1.137507),
               tolerance = 5e-6)
  expect_equal(unname(ci_hi), c(0.8465035, 0.6809798, 1.686011),
               tolerance = 5e-6)
})
