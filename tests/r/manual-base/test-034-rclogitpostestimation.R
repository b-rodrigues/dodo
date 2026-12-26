# Stata 19 Base Reference Manual — clogit postestimation
# https://www.stata.com/manuals/rclogitpostestimation.pdf
#
# Example 1 continues the clogitid model:
#   clogit y x1 x2, group(id)
#   predict phat
#   predict phat2 if e(sample)
# predict defaults to pc1, the probability of success given one success within
# group: exp(xb) / sum_j exp(xb_j) within each group.

test_that("clogit postestimation: manual example 1 predict pc1 and xb", {
  res <- run_manual_example(
    c(
      'use "clogitid.dta", clear',
      "clogit y x1 x2, group(id)",
      "predict idx, xb",
      "predict phat",
      "predict phat2 if e(sample)",
      "predict phat_pc1, pc1",
      "summarize idx phat phat2 phat_pc1",
      "bysort id: egen double gsum = total(phat)",
      "bysort id: egen double gsum2 = total(phat2)",
      "bysort id: egen double gsum_pc1 = total(phat_pc1)",
      "quietly summarize gsum",
      'display "GSUM_MIN=" r(min)',
      'display "GSUM_MAX=" r(max)',
      "quietly summarize gsum2",
      'display "GSUM2_MIN=" r(min)',
      'display "GSUM2_MAX=" r(max)',
      "quietly summarize gsum_pc1",
      'display "GSUM_PC1_MIN=" r(min)',
      'display "GSUM_PC1_MAX=" r(max)',
      'save "out.dta", replace'
    ),
    data = "clogitid"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(
    res,
    "option pc1 assumed; probability of success given one success within group"
  )
  expect_true(sum(grepl(
    "option pc1 assumed; probability of success given one success within group",
    res$lines, fixed = TRUE
  )) >= 2L)
  expect_manual_output_match(res, "idx\\s+369")
  expect_manual_output_match(res, "phat\\s+369")
  expect_manual_output_match(res, "phat2\\s+369")

  expect_equal(manual_num(res, "GSUM_MIN"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "GSUM_MAX"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "GSUM2_MIN"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "GSUM2_MAX"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "GSUM_PC1_MIN"), 1, tolerance = 1e-6)
  expect_equal(manual_num(res, "GSUM_PC1_MAX"), 1, tolerance = 1e-6)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  gs <- tapply(out$phat, out$id, sum)
  gs2 <- tapply(out$phat2, out$id, sum)
  gs_pc1 <- tapply(out$phat_pc1, out$id, sum)
  expect_equal(as.numeric(gs), rep(1, length(gs)), tolerance = 1e-6)
  expect_equal(as.numeric(gs2), rep(1, length(gs2)), tolerance = 1e-6)
  expect_equal(as.numeric(gs_pc1), rep(1, length(gs_pc1)), tolerance = 1e-6)
  # Match R oracle softmax within each group.
  p_oracle <- ave(exp(out$idx), out$id, FUN = function(z) z / sum(z))
  expect_equal(as.numeric(out$phat), as.numeric(p_oracle), tolerance = 1e-6)
  expect_equal(as.numeric(out$phat2), as.numeric(p_oracle), tolerance = 1e-6)
  expect_equal(as.numeric(out$phat_pc1), as.numeric(p_oracle), tolerance = 1e-6)
})

test_that("clogit postestimation: R oracle verifies pc1 predictions from clogit", {
  d <- haven::read_dta(manual_data_path("clogitid"))
  X <- cbind(d$x1, d$x2)
  y <- as.numeric(d$y)
  id <- d$id
  groups <- split(seq_along(y), id)
  y_split <- split(y, id)
  ll <- function(b) {
    eta <- as.numeric(X %*% b)
    total <- 0
    for (nm in names(groups)) {
      idx <- groups[[nm]]
      yy <- y_split[[nm]]
      k <- sum(yy)
      if (k == 0 || k == length(yy)) next
      w <- exp(eta[idx] - max(eta[idx]))
      poly <- numeric(k + 1)
      poly[1] <- 1
      for (wi in w) for (deg in rev(seq_len(k))) {
        poly[deg + 1] <- poly[deg + 1] + wi * poly[deg]
      }
      total <- total + sum(eta[idx][yy == 1]) - k * max(eta[idx]) -
        log(poly[k + 1])
    }
    -total
  }
  o <- optim(c(0, 0), ll, method = "BFGS",
             control = list(reltol = 1e-12, maxit = 1000))
  expect_equal(o$convergence, 0)
  expect_equal(unname(o$par), c(0.653363, 0.0659169), tolerance = 5e-5)

  idx <- as.numeric(X %*% o$par)
  phat <- ave(exp(idx), id, FUN = function(z) z / sum(z))
  expect_true(all(phat > 0 & phat < 1))
  expect_equal(as.numeric(tapply(phat, id, sum)), rep(1, length(unique(id))),
               tolerance = 1e-10)
})
