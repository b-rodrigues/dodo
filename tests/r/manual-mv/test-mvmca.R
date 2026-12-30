# Stata 19 Multivariate Statistics Reference Manual — mvmca
# https://www.stata.com/manuals/mvmca.pdf
# Commands extracted faithfully from the manual examples (13 commands).

test_that("MV manual mvmca: examples", {
  res <- run_manual_example(
    c(
      "use \"issp93.dta\"",
      "describe",
      "mca A B",
      "ca A B, norm(standard)",
      "mca A-D, normalize(principal)",
      "mcaplot, overlay origin",
      "mcaplot, overlay xnegate origin ylabel(-1(.5)1.5) xlabel(-1.5(.5)1)",
      "mca A-D, method(indicator)",
      "mcaplot, overlay origin",
      "mca A-D, method(burt) noadjust points(A)",
      "mca A-D, method(joint) norm(principal) points(A)",
      "mcaplot, overlay origin",
      "mcaplot, overlay ynegate origin ylabel(-1(.5)1.5) xlabel(-1.5(.5)1)"
    ),
    data = c("issp93")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

