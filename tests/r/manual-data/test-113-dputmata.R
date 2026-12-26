# Stata 19 Data Management Reference Manual — putmata
# https://www.stata.com/manuals/dputmata.pdf
#
# Use of putmata:
#   sysuse auto, clear
#   regress mpg weight displacement
#   putmata y=mpg X=(weight displacement 1)
#   mata
#   : pinv(X)*y
#   : end
#   mata: pinv(X)*X
#
# Constructing do-files (myfile.do):
#   use mydata, clear
#   putmata C
#   mata:
#   D = J(rows(C), 1, 0)
#   for (i=1; i<=rows(C); i++) {
#           for (j=1; j<=rows(C); j++) {
#                   if (C[j]>C[i]) D[i] = D[i] + (C[j] - C[i])
#           }
#   }
#   end
#   getmata D
#   save mydata, replace

test_that("dputmata: manual example posts y and X and checks pinv(X)*y", {
  res <- run_manual_example(c(
    "sysuse auto, clear",
    "regress mpg weight displacement",
    "putmata y=mpg X=(weight displacement 1)",
    "mata",
    ": pinv(X)*y",
    ": end",
    "mata: pinv(X)*X"
  ))
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # The least-squares coefficients equal those reported by regress.
  expect_manual_output_match(res, "-?\\.?0*0065671")
  expect_manual_output_match(res, "\\.?0*0052808")
  expect_manual_output_match(res, "40\\.08452")
  # pinv(X)*X is the 3 x 3 identity matrix.
  expect_manual_output_match(res, "^\\s*1\\s+0\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*0\\s+1\\s+0\\s*$")
  expect_manual_output_match(res, "^\\s*0\\s+0\\s+1\\s*$")
})

test_that("dputmata: manual do-file example computes D from C", {
  myfile <- c(
    "use mydata, clear",
    "putmata C",
    "mata:",
    "D = J(rows(C), 1, 0)",
    "for (i=1; i<=rows(C); i++) {",
    "        for (j=1; j<=rows(C); j++) {",
    "                if (C[j]>C[i]) D[i] = D[i] + (C[j] - C[i])",
    "        }",
    "}",
    "end",
    "getmata D",
    "save mydata, replace"
  )
  res <- run_manual_example(
    c(
      "do myfile",
      "list C D"
    ),
    files = list("myfile.do" = myfile),
    dfs = list(mydata = data.frame(C = c(1, 3, 2)))
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+3\\s*$")
  expect_manual_output_match(res, "2\\.\\s+3\\s+0\\s*$")
  expect_manual_output_match(res, "3\\.\\s+2\\s+1\\s*$")
})

test_that("dputmata: R oracle confirms the auto regression coefficients", {
  d <- manual_read_df("auto")
  fit <- lm(mpg ~ weight + displacement, data = d)
  expect_equal(unname(coef(fit)), c(40.08452233806103, -0.00656710512199028, 0.00528077503020485),
               tolerance = 1e-8)
  X <- cbind(d$weight, d$displacement, 1)
  expect_equal(unname(qr.solve(X, d$mpg)), unname(coef(fit)[c(2, 3, 1)]),
               tolerance = 1e-8)
})
