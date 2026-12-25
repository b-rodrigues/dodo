# Stata 19 Base Reference Manual — kappa
# https://www.stata.com/manuals/rkappa.pdf
#
# Examples 1-4 compute unweighted and weighted kappa for two radiologists'
# assessments in rate2.dta:
#   tabulate rada radb
#   kap rada radb
#   kap rada radb, wgt(w)
#   kap rada radb, wgt(w2)
#   kapwgt xm 1 \ .8 1 \ 0 0 1 \ 0 0 .8 1
#   kap rada radb, wgt(xm)

test_that("kappa: manual examples 1-4 unweighted and weighted agreement", {
  res <- run_manual_example(
    c(
      'use "rate2.dta", clear',
      "tabulate rada radb",
      "kap rada radb",
      "kap rada radb, wgt(w)",
      "kap rada radb, wgt(w2)",
      "kapwgt xm 1 \\ .8 1 \\ 0 0 1 \\ 0 0 .8 1",
      "kap rada radb, wgt(xm)"
    ),
    data = "rate2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Normal\\s+21\\s+12\\s+0\\s+0\\s+33")
  expect_manual_output_match(res, "Benign\\s+4\\s+17\\s+1\\s+0\\s+22")
  expect_manual_output_match(res, "Suspect\\s+3\\s+9\\s+15\\s+2\\s+29")
  expect_manual_output_match(res, "Cancer\\s+0\\s+0\\s+0\\s+1\\s+1")
  expect_manual_output_match(res, "Total\\s+28\\s+38\\s+16\\s+3\\s+85")

  expect_manual_output_match(res, "63\\.53%\\s+30\\.82%\\s+0\\.4728\\s+0\\.0694\\s+6\\.81\\s+0\\.0000")

  expect_manual_output_match(res, "Ratings weighted by:")
  expect_manual_output_match(res, "1\\.0000\\s+0\\.6667\\s+0\\.3333\\s+0\\.0000")
  expect_manual_output_match(res, "86\\.67%\\s+69\\.11%\\s+0\\.5684\\s+0\\.0788\\s+7\\.22\\s+0\\.0000")

  expect_manual_output_match(res, "1\\.0000\\s+0\\.8889\\s+0\\.5556\\s+0\\.0000")
  expect_manual_output_match(res, "94\\.77%\\s+84\\.09%\\s+0\\.6714\\s+0\\.1079\\s+6\\.22\\s+0\\.0000")

  expect_manual_output_match(res, "80\\.47%\\s+52\\.67%\\s+0\\.5874\\s+0\\.0865\\s+6\\.79\\s+0\\.0000")
})

test_that("kappa: R oracle recomputes unweighted and weighted kappa from the table", {
  d <- as.data.frame(haven::read_dta(manual_data_path("rate2")))
  tab <- table(d$rada, d$radb)
  expect_equal(dim(d), c(85L, 4L))
  expect_equal(as.vector(tab), c(21L, 4L, 3L, 0L, 12L, 17L, 9L, 0L,
                                   0L, 1L, 15L, 0L, 0L, 0L, 2L, 1L))

  n <- sum(tab)
  p <- tab / n
  po <- sum(diag(p))
  pe <- sum(rowSums(p) * colSums(p))
  expect_equal(round(po * 100, 2), 63.53)
  expect_equal(round(pe * 100, 2), 30.82)
  expect_equal(round((po - pe) / (1 - pe), 4), 0.4728)

  weights <- list(
    w = outer(1:4, 1:4, function(i, j) 1 - abs(i - j) / 3),
    w2 = outer(1:4, 1:4, function(i, j) 1 - ((i - j) / 3)^2),
    xm = matrix(c(1, .8, 0, 0,
                  .8, 1, 0, 0,
                  0, 0, 1, .8,
                  0, 0, .8, 1), 4, byrow = TRUE)
  )
  expected <- list(
    w = c(86.67, 69.11, 0.5684),
    w2 = c(94.77, 84.09, 0.6714),
    xm = c(80.47, 52.67, 0.5874)
  )
  for (nm in names(weights)) {
    W <- weights[[nm]]
    po_w <- sum(p * W)
    pe_w <- sum(outer(rowSums(p), colSums(p)) * W)
    kappa <- (po_w - pe_w) / (1 - pe_w)
    expect_equal(round(po_w * 100, 2), expected[[nm]][1])
    expect_equal(round(pe_w * 100, 2), expected[[nm]][2])
    expect_equal(round(kappa, 4), expected[[nm]][3])
  }
})
