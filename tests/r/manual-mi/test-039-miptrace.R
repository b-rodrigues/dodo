# Manual entry: https://www.stata.com/manuals/mimiimputemvn.pdf & mimiptrace.pdf
# Worked example from [MI] mi ptrace (Stata 19)

test_that("mi ptrace: describe and use with select() and double after mi impute mvn", {
  res <- run_manual_example(c(
    "use mvnexample0, clear",
    "mi impute mvn x1-x3, mcmconly prior(ridge, df(0.1)) initmcmc(em, iter(200) nolog) burnin(50) rseed(332247) saveptrace(parms)",
    "mi ptrace describe parms",
    "display \"NX=\" r(nx)",
    "display \"NY=\" r(ny)",
    "display \"X=\" r(x)",
    "display \"Y=\" r(y)",
    "mi ptrace use parms, clear",
    "display \"N1=\" _N",
    "save pt_all.dta, replace",
    "mi ptrace use parms, clear double select(b[*,*] v[*,=])",
    "display \"N2=\" _N",
    "save pt_sel.dta, replace"
  ), data = "mvnexample0")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "b\\[y, x\\]\\s+3 variables \\(3 x 1\\)")
  expect_manual_output_match(res, "v\\[y, y\\]\\s+6 variables \\(3 x 3, symmetric\\)")
  expect_manual_num_approx(res, "NX", 1, tol = 0)
  expect_manual_num_approx(res, "NY", 3, tol = 0)
  expect_equal(manual_tag(res, "X"), "_cons")
  expect_equal(manual_tag(res, "Y"), "x1 x2 x3")
  expect_manual_num_approx(res, "N1", 50, tol = 0)
  expect_manual_num_approx(res, "N2", 50, tol = 0)

  d_all <- read_dta(file.path(res$workdir, "pt_all.dta"))
  expect_equal(ncol(d_all), 2L + 3L + 6L) # m, iter, 3 b's, 6 v's
  expect_true(all(c("m", "iter", "b_y1x1", "b_y2x1", "b_y3x1", "v_y1y1", "v_y2y1", "v_y2y2", "v_y3y1", "v_y3y2", "v_y3y3") %in% names(d_all)))

  d_sel <- read_dta(file.path(res$workdir, "pt_sel.dta"))
  expect_equal(sort(names(d_sel)), sort(c("m", "iter", "b_y1x1", "b_y2x1", "b_y3x1", "v_y1y1", "v_y2y2", "v_y3y3")))
})
