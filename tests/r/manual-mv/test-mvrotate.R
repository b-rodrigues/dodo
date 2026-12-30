# Stata 19 Multivariate Statistics Reference Manual — mvrotate
# https://www.stata.com/manuals/mvrotate.pdf
# Commands extracted faithfully from the manual examples (31 commands).

test_that("MV manual mvrotate: examples", {
  res <- run_manual_example(
    c(
      "matrix input R = (1000 846 805 859 473 398 301 382 \\ 846 1000 881 826 376 326 277 415 \\ 805 881 1000 801 380 319 237 345 \\ 859 826 801 1000 436 329 327 365 \\ 473 376 380 436 1000 762 730 629 \\ 398 326 319 329 762 1000 583 577 \\ 301 277 237 327 730 583 1000 539 \\ 382 415 345 365 629 577 539 1000)",
      "matrix R = R/1000",
      "matrix colnames R = height      arm_span     fore_arm   lower_leg weight      bitrod       ch_girth   ch_width",
      "matrix rownames R = height      arm_span     fore_arm   lower_leg weight      bitrod       ch_girth   ch_width",
      "matlist R, border format(%7.3f)",
      "factormat R, n(305) fac(2) ipf",
      "loadingplot, xlab(0(.2)1) ylab(-.4(.2).6) aspect(1) yline(0) xline(0)",
      "rotate",
      "loadingplot, xlab(0(.2)1) ylab(0(.2)1) aspect(1) yline(0) xline(0)",
      "rotate, orthogonal varimax",
      "rotate, normalize",
      "ereturn list",
      "rotate, clear",
      "rotate, quartimax normalize",
      "rotate, oblimin(0.5) normalize",
      "rotate, quartimax",
      "rotate, oblimin(0)",
      "rotate, cf(0)",
      "rotate, varimax",
      "rotate, oblimin(1)",
      "rotate, cf(0.125)",
      "factormat R, n(305) fac(2) ipf",
      "estat common",
      "rotate, oblimin oblique normalize",
      "estat common",
      "set seed 123",
      "rotate, oblimin oblique normalize protect(10)",
      "matrix W = ( 1,0 \\ 1,0 \\ 1,0 \\ 1,0 \\ 0,1 \\ 0,1 \\ 0,1 \\ 0,1 )",
      "matrix list W",
      "rotate, target(W) normalize",
      "rotate, promax normalize"
    ),
    data = character()
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

