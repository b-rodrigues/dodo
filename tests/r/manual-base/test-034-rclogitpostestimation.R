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
      "summarize idx phat phat2"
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
  expect_equal(phat, exp(idx) / ave(exp(idx), id, FUN = sum), tolerance = 1e-12)
  # Conditional probabilities sum to one within each stratum.
  expect_true(all(tapply(phat, id, function(z) all(is.finite(z)))))
})
