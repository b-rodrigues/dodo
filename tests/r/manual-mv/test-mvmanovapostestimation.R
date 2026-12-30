# Stata 19 Multivariate Statistics Reference Manual — mvmanovapostestimation
# https://www.stata.com/manuals/mvmanovapostestimation.pdf
# Commands extracted faithfully from the manual examples (35 commands).

test_that("MV manual mvmanovapostestimation: examples", {
  res <- run_manual_example(
    c(
      "use \"rootstock.dta\"",
      "manova y1 y2 y3 y4 = rootstock",
      "test [y3]3.rootstock = ([y3]1.rootstock + [y3]2.rootstock)/2",
      "lincom [y3]4.rootstock - [y1]4.rootstock",
      "use \"metabolic.dta\"",
      "manova y1 y2 = group",
      "manovatest group",
      "manovatest, showorder",
      "matrix c1 = (3,-1,-1,-1,0)",
      "manovatest, test(c1)",
      "matrix c2 = (0,-1,-1,2,0)",
      "manovatest, test(c2)",
      "matrix c3 = (0,1,-1,0,0)",
      "manovatest, test(c3)",
      "matrix c1w = (14,-7,-5,-2,0)",
      "manovatest, test(c1w)",
      "matrix c2w = (0,-7,-5,12,0)",
      "manovatest, test(c2w)",
      "use \"jaw.dta\"",
      "manova y1 y2 y3 = gender fracture gender#fracture",
      "margins gender#fracture, predict(equation(y1))",
      "margins gender#fracture, predict(equation(y2))",
      "margins gender#fracture, predict(equation(y3))",
      "contrast gender@fracture#_eqns, mcompare(scheffe)",
      "predict y1res, residual equation(y1)",
      "predict y2res, residual equation(y2)",
      "predict y3res, residual equation(y3)",
      "list gender fracture y1res y2res y3res",
      "use \"videotrainer.dta\", clear",
      "manova primary extra = video / store|video / associate|store|video /, dropemptycells",
      "manovatest video / store|video associate|store|video",
      "manovatest store|video associate|store|video",
      "mat primonly = (1,0)",
      "manovatest video / store|video associate|store|video, ytransform(primonly)",
      "manovatest store|video associate|store|video, ytransform(primonly)"
    ),
    data = c("rootstock", "metabolic", "jaw", "videotrainer")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

